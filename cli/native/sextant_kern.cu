// Sextant command-line kernels: the compute shaders of Sextant MR and Sextant Refine (WGSL in the browser release) as
// CUDA kernels, served to the Node front end over stdin/stdout. One source, two builds:
//   nvcc -O3 -o sextant-cuda sextant_kern.cu                 CUDA (the real thing)
//   g++  -O3 -fopenmp -x c++ -DSX_HOST -o sextant-host ...   same kernel bodies on CPU threads (testing, no GPU)
// Each kernel body computes ONE output element (one grid point, rotation, translation, reflection or atom); the CUDA
// build runs one thread per element, the host build an OpenMP loop. Phases are wrapped to [0,1) before the float
// sine/cosine, as in the shaders; sums are accumulated in double.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <cmath>
#include <string>
#include <vector>
#include <map>
#include <new>
#ifdef _WIN32
#include <io.h>
#include <fcntl.h>
#endif

#ifdef __CUDACC__
  #include <cuda_runtime.h>
  #define DEV __host__ __device__ inline
#else
  #define DEV static inline
  #ifdef _OPENMP
  #include <omp.h>
  #endif
#endif

typedef long long i64;
#define TAUF 6.283185307179586f
#define PI2X2 19.739208802178716f /* 2 pi^2 */

// ------------------------------------------------------------------ small helpers usable on the device
DEV float fractf(float x) { return x - floorf(x); }
DEV double fractd(double x) { return x - floor(x); }
DEV void cis(float turns, float& c, float& s) { float ph = TAUF * turns; c = cosf(ph); s = sinf(ph); }
// v rotated by the inverse of the unit quaternion q = (x, y, z, w)
DEV void invrot(const float* q, float vx, float vy, float vz, float& ox, float& oy, float& oz) {
  float ux = -q[0], uy = -q[1], uz = -q[2];
  float tx = 2.0f * (uy * vz - uz * vy), ty = 2.0f * (uz * vx - ux * vz), tz = 2.0f * (ux * vy - uy * vx);
  ox = vx + q[3] * tx + (uy * tz - uz * ty);
  oy = vy + q[3] * ty + (uz * tx - ux * tz);
  oz = vz + q[3] * tz + (ux * ty - uy * tx);
}
DEV float ccsum(double sx, double sxx, double sxy, double sw, double swy, double swyy) {
  double num = sw * sxy - sx * swy;
  double den = (sw * sxx - sx * sx) * (sw * swyy - swy * swy);
  if (!(den > 0.0)) return 0.0f;
  return (float)(num / sqrt(den));
}

// ------------------------------------------------------------------ MR 1: intensity of the model's transform on a grid
struct GridA { const float* atoms; float* grid; int n, natoms; float dq, c, qmax2; };
DEV void k_grid(const GridA& a, i64 idx) {
  int n = a.n;
  int i = (int)(idx / ((i64)n * n)), j = (int)((idx / n) % n), k = (int)(idx % n);
  float qx = ((float)i - a.c) * a.dq, qy = ((float)j - a.c) * a.dq, qz = ((float)k - a.c) * a.dq;
  if (qx * qx + qy * qy + qz * qz > a.qmax2) { a.grid[idx] = 0.0f; return; }
  double re = 0.0, im = 0.0;
  for (int m = 0; m < a.natoms; m++) {
    const float* A = a.atoms + 4 * (i64)m; float c, s;
    cis(fractf(qx * A[0] + qy * A[1] + qz * A[2]), c, s);
    re += A[3] * c; im += A[3] * s;
  }
  a.grid[idx] = (float)(re * re + im * im);
}

// ------------------------------------------------------------------ MR 2: rotation function (one orientation per element)
struct RotA { const float *grid, *pv, *rd, *quats; float* out; int n, nr, nk; float c, invdq; double sw, swy, swyy; i64 off; };
DEV float gridInterp(const float* g, int n, float x, float y, float z) {
  float fx = floorf(x), fy = floorf(y), fz = floorf(z);
  int i0 = (int)fx, j0 = (int)fy, k0 = (int)fz;
  if (i0 < 0 || j0 < 0 || k0 < 0 || i0 >= n - 1 || j0 >= n - 1 || k0 >= n - 1) return 0.0f;
  float dx = x - fx, dy = y - fy, dz = z - fz;
  i64 b = ((i64)i0 * n + j0) * n + k0, nn = (i64)n * n;
  float c00 = g[b] + (g[b + nn] - g[b]) * dx;
  float c01 = g[b + 1] + (g[b + nn + 1] - g[b + 1]) * dx;
  float c10 = g[b + n] + (g[b + nn + n] - g[b + n]) * dx;
  float c11 = g[b + n + 1] + (g[b + nn + n + 1] - g[b + n + 1]) * dx;
  float c0 = c00 + (c10 - c00) * dy, c1 = c01 + (c11 - c01) * dy;
  return c0 + (c1 - c0) * dz;
}
DEV void k_rot(const RotA& a, i64 e) {
  const float* q = a.quats + 4 * (a.off + e);
  double sx = 0, sxx = 0, sxy = 0;
  for (int r = 0; r < a.nr; r++) {
    float x = 0.0f;
    for (int k = 0; k < a.nk; k++) {
      const float* p = a.pv + 4 * ((i64)r * a.nk + k); float gx, gy, gz;
      invrot(q, p[0], p[1], p[2], gx, gy, gz);
      x += gridInterp(a.grid, a.n, gx * a.invdq + a.c, gy * a.invdq + a.c, gz * a.invdq + a.c);
    }
    const float* d = a.rd + 4 * (i64)r;
    double xv = (double)x * d[2], w = d[1];
    sx += w * xv; sxx += w * xv * xv; sxy += w * xv * d[0];
  }
  a.out[e] = ccsum(sx, sxx, sxy, a.sw, a.swy, a.swyy);
}

// ------------------------------------------------------------------ MR 3: structure factors of the rotated model
struct SfA { const float *atoms, *pv; float* out; int natoms; float q[4]; i64 off; };
DEV void k_sf(const SfA& a, i64 e) {
  i64 idx = a.off + e;
  const float* p = a.pv + 4 * idx; float qx, qy, qz;
  invrot(a.q, p[0], p[1], p[2], qx, qy, qz);
  double re = 0.0, im = 0.0;
  for (int m = 0; m < a.natoms; m++) {
    const float* A = a.atoms + 4 * (i64)m; float c, s;
    cis(fractf(qx * A[0] + qy * A[1] + qz * A[2]), c, s);
    re += A[3] * c; im += A[3] * s;
  }
  float cb, sb; cis(p[3], cb, sb);
  a.out[2 * idx] = (float)(re * cb - im * sb); a.out[2 * idx + 1] = (float)(re * sb + im * cb);
}

// ------------------------------------------------------------------ MR 4: translation function (one translation per element)
struct TfA { const float *av, *cv, *ff, *rd; float* out; int nr, nk, ny, nz, fx, fy, fz; double sw, swy, swyy; i64 off; };
DEV float tfScore(const float* av, const float* cv, const float* ff, const float* rd, int nr, int nk, double tx, double ty, double tz, double sw, double swy, double swyy) {
  double sx = 0, sxx = 0, sxy = 0;
  for (int r = 0; r < nr; r++) {
    float Fr = ff[2 * (i64)r], Fi = ff[2 * (i64)r + 1];
    for (int k = 0; k < nk; k++) {
      i64 i = (i64)r * nk + k; const float* h = av + 4 * i; float c, s;
      cis((float)fractd(h[0] * tx + h[1] * ty + h[2] * tz), c, s);
      Fr += cv[2 * i] * c - cv[2 * i + 1] * s; Fi += cv[2 * i] * s + cv[2 * i + 1] * c;
    }
    const float* d = rd + 4 * (i64)r;
    double x = ((double)Fr * Fr + (double)Fi * Fi) * d[2], w = d[1];
    sx += w * x; sxx += w * x * x; sxy += w * x * d[0];
  }
  return ccsum(sx, sxx, sxy, sw, swy, swyy);
}
DEV void k_tf(const TfA& a, i64 e) {
  i64 tid = a.off + e;
  int u = (int)(tid / ((i64)a.ny * a.nz)), v = (int)((tid / a.nz) % a.ny), w = (int)(tid % a.nz);
  a.out[e] = tfScore(a.av, a.cv, a.ff, a.rd, a.nr, a.nk, (double)u / a.fx, (double)v / a.fy, (double)w / a.fz, a.sw, a.swy, a.swyy);
}
// the same score for a list of arbitrary translations of one orientation (pose refinement)
struct PoseA { const float *av, *cv, *ff, *rd, *tl; float* out; int nr, nk; double sw, swy, swyy; };
DEV void k_pose(const PoseA& a, i64 e) {
  const float* t = a.tl + 3 * e;
  a.out[e] = tfScore(a.av, a.cv, a.ff, a.rd, a.nr, a.nk, t[0], t[1], t[2], a.sw, a.swy, a.swyy);
}

// ------------------------------------------------------------------ MR 5: structure factors with form factors and B (phased MTZ)
struct FcA { const float *hs, *atoms, *fe; const uint32_t* el; float* out; int natoms, nel; i64 off; };
DEV void k_fc(const FcA& a, i64 e) {
  i64 r = a.off + e; const float* h = a.hs + 4 * r;
  double re = 0.0, im = 0.0;
  for (int m = 0; m < a.natoms; m++) {
    const float* A = a.atoms + 4 * (i64)m; float c, s;
    float f = a.fe[r * a.nel + a.el[m]] * expf(-0.25f * A[3] * h[3]);
    cis(fractf(h[0] * A[0] + h[1] * A[1] + h[2] * A[2]), c, s);
    re += f * c; im += f * s;
  }
  a.out[2 * e] = (float)re; a.out[2 * e + 1] = (float)im;
}

// ------------------------------------------------------------------ Refine: structure factors and their gradients
// OPS: per operator 4 x vec4 (rows of R with t in w; 4th unused). A0: frac x,y,z, occ. A1: U11,U22,U33,U12. A2: U13,U23,element,aniso.
struct RfA { const float *ops, *hkl, *a0, *a1, *a2, *fe, *g; float* out; int nrefl, natoms, nops, nel; float mt[9]; i64 off; };
DEV void hsOf(const float* ops, int o, const float* h, float& x, float& y, float& z, float& sh) {
  const float *r0 = ops + 16 * (i64)o, *r1 = r0 + 4, *r2 = r0 + 8;
  x = h[0] * r0[0] + h[1] * r1[0] + h[2] * r2[0];
  y = h[0] * r0[1] + h[1] * r1[1] + h[2] * r2[1];
  z = h[0] * r0[2] + h[1] * r1[2] + h[2] * r2[2];
  sh = h[0] * r0[3] + h[1] * r1[3] + h[2] * r2[3];
}
DEV void qOf(const float* mt, float hx, float hy, float hz, float& qx, float& qy, float& qz) {
  qx = mt[0] * hx + mt[1] * hy + mt[2] * hz; qy = mt[3] * hx + mt[4] * hy + mt[5] * hz; qz = mt[6] * hx + mt[7] * hy + mt[8] * hz;
}
DEV float qUq(float qx, float qy, float qz, const float* u1, const float* u2) {
  return u1[0] * qx * qx + u1[1] * qy * qy + u1[2] * qz * qz + 2.0f * (u1[3] * qx * qy + u2[0] * qx * qz + u2[1] * qy * qz);
}
DEV void k_rffc(const RfA& a, i64 e) {
  i64 r = a.off + e; const float* h = a.hkl + 4 * r; float s2 = h[3];
  double re = 0.0, im = 0.0;
  for (int m = 0; m < a.natoms; m++) {
    const float *A0 = a.a0 + 4 * (i64)m, *A1 = a.a1 + 4 * (i64)m, *A2 = a.a2 + 4 * (i64)m;
    if (A0[3] == 0.0f) continue;
    float base = A0[3] * a.fe[r * a.nel + (int)A2[2]];
    bool aniso = A2[3] > 0.5f;
    if (!aniso) base *= expf(-PI2X2 * A1[0] * s2);
    float sr = 0.0f, si = 0.0f;
    for (int o = 0; o < a.nops; o++) {
      float hx, hy, hz, sh, c, s; hsOf(a.ops, o, h, hx, hy, hz, sh);
      cis(fractf(hx * A0[0] + hy * A0[1] + hz * A0[2] + sh), c, s);
      float w = 1.0f;
      if (aniso) { float qx, qy, qz; qOf(a.mt, hx, hy, hz, qx, qy, qz); w = expf(-PI2X2 * qUq(qx, qy, qz, A1, A2)); }
      sr += w * c; si += w * s;
    }
    re += base * sr; im += base * si;
  }
  a.out[2 * e] = (float)re; a.out[2 * e + 1] = (float)im;
}
// per atom: (gx,gy,gz,gocc), (gU11,gU22,gU33,gU12), (gU13,gU23,0,0)
DEV void k_rfgrad(const RfA& a, i64 e) {
  i64 ai = a.off + e;
  const float *A0 = a.a0 + 4 * ai, *A1 = a.a1 + 4 * ai, *A2 = a.a2 + 4 * ai;
  int el = (int)A2[2]; bool aniso = A2[3] > 0.5f;
  double gx = 0, gy = 0, gz = 0, gocc = 0, u0 = 0, u1 = 0, u2 = 0, u3 = 0, u4 = 0, u5 = 0;
  for (int r = 0; r < a.nrefl; r++) {
    float g0 = a.g[2 * (i64)r], g1 = a.g[2 * (i64)r + 1];
    if (g0 == 0.0f && g1 == 0.0f) continue;
    const float* h = a.hkl + 4 * (i64)r;
    float base = a.fe[(i64)r * a.nel + el];
    if (!aniso) base *= expf(-PI2X2 * A1[0] * h[3]);
    for (int o = 0; o < a.nops; o++) {
      float hx, hy, hz, sh, c, s; hsOf(a.ops, o, h, hx, hy, hz, sh);
      cis(fractf(hx * A0[0] + hy * A0[1] + hz * A0[2] + sh), c, s);
      float w = base, qx = 0, qy = 0, qz = 0;
      if (aniso) { qOf(a.mt, hx, hy, hz, qx, qy, qz); w *= expf(-PI2X2 * qUq(qx, qy, qz, A1, A2)); }
      float tr = w * c, ti = w * s;
      float reC = g0 * tr + g1 * ti, imC = g0 * ti - g1 * tr;
      gocc += reC;
      float k = TAUF * A0[3] * imC;
      gx -= k * hx; gy -= k * hy; gz -= k * hz;
      float f = -PI2X2 * A0[3] * reC;
      if (aniso) { u0 += f * qx * qx; u1 += f * qy * qy; u2 += f * qz * qz; u3 += f * 2.0f * qx * qy; u4 += f * 2.0f * qx * qz; u5 += f * 2.0f * qy * qz; }
      else u0 += f * h[3];
    }
  }
  float* o = a.out + 12 * e;
  o[0] = (float)gx; o[1] = (float)gy; o[2] = (float)gz; o[3] = (float)gocc;
  o[4] = (float)u0; o[5] = (float)u1; o[6] = (float)u2; o[7] = (float)u3;
  o[8] = (float)u4; o[9] = (float)u5; o[10] = 0.0f; o[11] = 0.0f;
}

// ------------------------------------------------------------------ launchers: CUDA grid or OpenMP loop
static void fail(const std::string& m) { throw std::string(m); }
#ifdef __CUDACC__
static void ck(cudaError_t e, const char* what) { if (e != cudaSuccess) fail(std::string("CUDA ") + what + ": " + cudaGetErrorString(e)); }
#define KERNEL(NAME, ARGS) \
  __global__ void NAME##_g(ARGS a, i64 n) { i64 i = (i64)blockIdx.x * blockDim.x + threadIdx.x; if (i < n) NAME(a, i); } \
  static void NAME##_run(const ARGS& a, i64 n) { if (n <= 0) return; const int tb = 128; \
    NAME##_g<<<(unsigned)((n + tb - 1) / tb), tb>>>(a, n); ck(cudaGetLastError(), #NAME " launch"); ck(cudaDeviceSynchronize(), #NAME); }
static void* dalloc(size_t b) { void* p = 0; ck(cudaMalloc(&p, b ? b : 4), "malloc"); return p; }
static void dfree(void* p) { if (p) cudaFree(p); }
static void dput(void* d, const void* h, size_t b) { if (b) ck(cudaMemcpy(d, h, b, cudaMemcpyHostToDevice), "upload"); }
static void dget(void* h, const void* d, size_t b) { if (b) ck(cudaMemcpy(h, d, b, cudaMemcpyDeviceToHost), "download"); }
static std::string devName() {
  int dev = 0; cudaGetDevice(&dev); cudaDeviceProp p; if (cudaGetDeviceProperties(&p, dev) != cudaSuccess) return "CUDA";
  char buf[400]; snprintf(buf, sizeof buf, "%s, %.0f GB, CUDA %d.%d", p.name, p.totalGlobalMem / 1073741824.0, CUDART_VERSION / 1000, (CUDART_VERSION % 1000) / 10);
  return buf;
}
static const char* BUILD = "CUDA";
#else
#define KERNEL(NAME, ARGS) \
  static void NAME##_run(const ARGS& a, i64 n) { _Pragma("omp parallel for schedule(dynamic, 8)") for (i64 i = 0; i < n; i++) NAME(a, i); }
static void* dalloc(size_t b) { void* p = malloc(b ? b : 4); if (!p) fail("out of memory"); return p; }
static void dfree(void* p) { free(p); }
static void dput(void* d, const void* h, size_t b) { memcpy(d, h, b); }
static void dget(void* h, const void* d, size_t b) { memcpy(h, d, b); }
static std::string devName() {
  int t = 1;
  #ifdef _OPENMP
  t = omp_get_max_threads();
  #endif
  return "host build, " + std::to_string(t) + " CPU threads (no GPU)";
}
static const char* BUILD = "CPU-native";
#endif
KERNEL(k_grid, GridA)
KERNEL(k_rot, RotA)
KERNEL(k_sf, SfA)
KERNEL(k_tf, TfA)
KERNEL(k_pose, PoseA)
KERNEL(k_fc, FcA)
KERNEL(k_rffc, RfA)
KERNEL(k_rfgrad, RfA)

// ------------------------------------------------------------------ the server
// request : u32 magic 'SXK1', u32 op, u32 nNums, u32 nBufs, u64 payloadBytes | f64 nums[nNums] | u32 bufs[nBufs] | payload
// reply   : u32 status (0 ok), u32 reserved, u64 bytes | bytes (result, or the error text when status != 0)
struct Buf { void* p; size_t bytes; };
static std::map<uint32_t, Buf> BUFS;
static void rd(void* p, size_t n) { size_t got = 0; while (got < n) { size_t k = fread((char*)p + got, 1, n - got, stdin); if (!k) exit(0); got += k; } }
static void reply(uint32_t status, const void* p, uint64_t n) {
  uint32_t h[2] = { status, 0 }; fwrite(h, 4, 2, stdout); fwrite(&n, 8, 1, stdout); if (n) fwrite(p, 1, n, stdout); fflush(stdout);
}
static const float* B(const std::vector<uint32_t>& ids, size_t k, size_t needBytes = 0) {
  if (k >= ids.size()) fail("missing buffer argument");
  std::map<uint32_t, Buf>::iterator it = BUFS.find(ids[k]);
  if (it == BUFS.end()) fail("unknown buffer " + std::to_string(ids[k]));
  if (it->second.bytes < needBytes) fail("buffer " + std::to_string(k) + " too small: " + std::to_string(it->second.bytes) + " < " + std::to_string(needBytes));
  return (const float*)it->second.p;
}
struct Out { void* d; size_t bytes; std::vector<char> h; Out(size_t b) : d(dalloc(b)), bytes(b), h(b) {} ~Out() { dfree(d); } void send() { dget(h.data(), d, bytes); reply(0, h.data(), bytes); } };

enum { OP_INFO = 1, OP_PUT = 2, OP_FREE = 3, OP_GET = 4, OP_GRID = 10, OP_ROT = 11, OP_SF = 12, OP_TF = 13, OP_POSE = 14, OP_FC = 15, OP_RFFC = 20, OP_RFGRAD = 21 };

static void handle(uint32_t op, const std::vector<double>& N, const std::vector<uint32_t>& ids, std::vector<char>& payload) {
  #define NUM(k) (k < N.size() ? N[k] : (fail("missing numeric argument"), 0.0))
  switch (op) {
    case OP_INFO: { std::string s = std::string(BUILD) + "|" + devName(); reply(0, s.data(), s.size()); return; }
    case OP_PUT: { // nums: id ; payload: bytes
      uint32_t id = (uint32_t)NUM(0); std::map<uint32_t, Buf>::iterator it = BUFS.find(id);
      if (it != BUFS.end()) { dfree(it->second.p); BUFS.erase(it); }
      Buf b; b.bytes = payload.size(); b.p = dalloc(b.bytes); dput(b.p, payload.data(), b.bytes); BUFS[id] = b; reply(0, 0, 0); return;
    }
    case OP_FREE: { for (size_t k = 0; k < ids.size(); k++) { std::map<uint32_t, Buf>::iterator it = BUFS.find(ids[k]); if (it != BUFS.end()) { dfree(it->second.p); BUFS.erase(it); } } reply(0, 0, 0); return; }
    case OP_GET: { size_t nb = 0; std::map<uint32_t, Buf>::iterator it = BUFS.find(ids.size() ? ids[0] : 0); if (it == BUFS.end()) fail("unknown buffer"); nb = it->second.bytes; std::vector<char> h(nb); dget(h.data(), it->second.p, nb); reply(0, h.data(), nb); return; }
    case OP_GRID: { // nums: outId, n, natoms, dq, c, qmax2 ; bufs: atoms  -> grid kept on the device as outId
      uint32_t id = (uint32_t)NUM(0); GridA a; a.n = (int)NUM(1); a.natoms = (int)NUM(2); a.dq = (float)NUM(3); a.c = (float)NUM(4); a.qmax2 = (float)NUM(5);
      i64 tot = (i64)a.n * a.n * a.n; a.atoms = B(ids, 0, 16 * (size_t)a.natoms);
      Buf b; b.bytes = 4 * (size_t)tot; b.p = dalloc(b.bytes); a.grid = (float*)b.p;
      try { k_grid_run(a, tot); } catch (...) { dfree(b.p); throw; }
      std::map<uint32_t, Buf>::iterator it = BUFS.find(id); if (it != BUFS.end()) dfree(it->second.p);
      BUFS[id] = b; reply(0, 0, 0); return;
    }
    case OP_ROT: { // nums: off, cnt, n, nr, nk, c, invdq, sw, swy, swyy ; bufs: grid, pv, rd, quats
      RotA a; a.off = (i64)NUM(0); i64 cnt = (i64)NUM(1); a.n = (int)NUM(2); a.nr = (int)NUM(3); a.nk = (int)NUM(4); a.c = (float)NUM(5); a.invdq = (float)NUM(6); a.sw = NUM(7); a.swy = NUM(8); a.swyy = NUM(9);
      a.grid = B(ids, 0, 4 * (size_t)a.n * a.n * a.n); a.pv = B(ids, 1, 16 * (size_t)a.nr * a.nk); a.rd = B(ids, 2, 16 * (size_t)a.nr); a.quats = B(ids, 3, 16 * (size_t)(a.off + cnt));
      Out o(4 * (size_t)cnt); a.out = (float*)o.d; k_rot_run(a, cnt); o.send(); return;
    }
    case OP_SF: { // nums: outId (0 = none), download (0/1), total, natoms, qx, qy, qz, qw ; bufs: atoms, pv
      uint32_t id = (uint32_t)NUM(0); bool down = NUM(1) != 0; i64 tot = (i64)NUM(2); SfA a; a.natoms = (int)NUM(3); a.q[0] = (float)NUM(4); a.q[1] = (float)NUM(5); a.q[2] = (float)NUM(6); a.q[3] = (float)NUM(7); a.off = 0;
      a.atoms = B(ids, 0, 16 * (size_t)a.natoms); a.pv = B(ids, 1, 16 * (size_t)tot);
      Buf b; b.bytes = 8 * (size_t)tot; b.p = dalloc(b.bytes); a.out = (float*)b.p;
      try { k_sf_run(a, tot); } catch (...) { dfree(b.p); throw; }
      if (down) { std::vector<char> h(b.bytes); dget(h.data(), b.p, b.bytes); reply(0, h.data(), b.bytes); } else reply(0, 0, 0);
      if (id) { std::map<uint32_t, Buf>::iterator it = BUFS.find(id); if (it != BUFS.end()) dfree(it->second.p); BUFS[id] = b; } else dfree(b.p);
      return;
    }
    case OP_TF: { // nums: off, cnt, nr, nk, ny, nz, fx, fy, fz, sw, swy, swyy ; bufs: av, cv, ff, rd
      TfA a; a.off = (i64)NUM(0); i64 cnt = (i64)NUM(1); a.nr = (int)NUM(2); a.nk = (int)NUM(3); a.ny = (int)NUM(4); a.nz = (int)NUM(5); a.fx = (int)NUM(6); a.fy = (int)NUM(7); a.fz = (int)NUM(8); a.sw = NUM(9); a.swy = NUM(10); a.swyy = NUM(11);
      size_t nrk = (size_t)a.nr * a.nk; a.av = B(ids, 0, 16 * nrk); a.cv = B(ids, 1, 8 * nrk); a.ff = B(ids, 2, 8 * (size_t)a.nr); a.rd = B(ids, 3, 16 * (size_t)a.nr);
      Out o(4 * (size_t)cnt); a.out = (float*)o.d; k_tf_run(a, cnt); o.send(); return;
    }
    case OP_POSE: { // nums: np, nr, nk, sw, swy, swyy ; bufs: av, cv, ff, rd, tl (3 floats per pose)
      PoseA a; i64 np = (i64)NUM(0); a.nr = (int)NUM(1); a.nk = (int)NUM(2); a.sw = NUM(3); a.swy = NUM(4); a.swyy = NUM(5);
      size_t nrk = (size_t)a.nr * a.nk; a.av = B(ids, 0, 16 * nrk); a.cv = B(ids, 1, 8 * nrk); a.ff = B(ids, 2, 8 * (size_t)a.nr); a.rd = B(ids, 3, 16 * (size_t)a.nr); a.tl = B(ids, 4, 12 * (size_t)np);
      Out o(4 * (size_t)np); a.out = (float*)o.d; k_pose_run(a, np); o.send(); return;
    }
    case OP_FC: { // nums: off, cnt, natoms, nel ; bufs: hs, atoms, el, fe
      FcA a; a.off = (i64)NUM(0); i64 cnt = (i64)NUM(1); a.natoms = (int)NUM(2); a.nel = (int)NUM(3);
      a.hs = B(ids, 0, 16 * (size_t)(a.off + cnt)); a.atoms = B(ids, 1, 16 * (size_t)a.natoms); a.el = (const uint32_t*)B(ids, 2, 4 * (size_t)a.natoms); a.fe = B(ids, 3, 4 * (size_t)(a.off + cnt) * a.nel);
      Out o(8 * (size_t)cnt); a.out = (float*)o.d; k_fc_run(a, cnt); o.send(); return;
    }
    case OP_RFFC: case OP_RFGRAD: { // nums: off, cnt, nrefl, natoms, nops, nel, mt[9] ; bufs: ops, hkl, a0, a1, a2, fe [, g]
      RfA a; a.off = (i64)NUM(0); i64 cnt = (i64)NUM(1); a.nrefl = (int)NUM(2); a.natoms = (int)NUM(3); a.nops = (int)NUM(4); a.nel = (int)NUM(5);
      for (int k = 0; k < 9; k++) a.mt[k] = (float)NUM(6 + k);
      a.ops = B(ids, 0, 64 * (size_t)a.nops); a.hkl = B(ids, 1, 16 * (size_t)a.nrefl); a.a0 = B(ids, 2, 16 * (size_t)a.natoms); a.a1 = B(ids, 3, 16 * (size_t)a.natoms); a.a2 = B(ids, 4, 16 * (size_t)a.natoms);
      a.fe = B(ids, 5, 4 * (size_t)a.nrefl * a.nel); a.g = 0;
      if (op == OP_RFFC) { Out o(8 * (size_t)cnt); a.out = (float*)o.d; k_rffc_run(a, cnt); o.send(); }
      else { a.g = B(ids, 6, 8 * (size_t)a.nrefl); Out o(48 * (size_t)cnt); a.out = (float*)o.d; k_rfgrad_run(a, cnt); o.send(); }
      return;
    }
    default: fail("unknown operation " + std::to_string(op));
  }
}

int main(int argc, char** argv) {
  #ifdef _WIN32
  _setmode(_fileno(stdin), _O_BINARY); _setmode(_fileno(stdout), _O_BINARY);
  #endif
  int gpu = -1;
  for (int k = 1; k < argc; k++) {
    if (!strcmp(argv[k], "--gpu") && k + 1 < argc) gpu = atoi(argv[++k]);
    else if (!strcmp(argv[k], "--info")) { if (gpu >= 0) { 
      #ifdef __CUDACC__
      cudaSetDevice(gpu);
      #endif
      } try { printf("%s | %s\n", BUILD, devName().c_str()); } catch (const std::string& e) { fprintf(stderr, "%s\n", e.c_str()); return 2; } return 0; }
  }
  #ifdef __CUDACC__
  if (gpu >= 0 && cudaSetDevice(gpu) != cudaSuccess) { fprintf(stderr, "sextant-cuda: cannot select GPU %d\n", gpu); return 2; }
  { int n = 0; if (cudaGetDeviceCount(&n) != cudaSuccess || n < 1) { fprintf(stderr, "sextant-cuda: no CUDA device found\n"); return 2; } }
  #else
  (void)gpu;
  #endif
  setvbuf(stdout, 0, _IOFBF, 1 << 20);
  for (;;) {
    uint32_t h[4]; uint64_t pb; rd(h, 16); rd(&pb, 8);
    if (h[0] != 0x314B5853u) { const char* m = "bad request header"; reply(1, m, strlen(m)); return 1; }
    std::vector<double> nums(h[2]); std::vector<uint32_t> ids(h[3]); std::vector<char> payload((size_t)pb);
    if (h[2]) rd(nums.data(), 8 * (size_t)h[2]); if (h[3]) rd(ids.data(), 4 * (size_t)h[3]); if (pb) rd(payload.data(), (size_t)pb);
    try { handle(h[1], nums, ids, payload); }
    catch (const std::string& e) { reply(1, e.data(), e.size()); }
    catch (const std::bad_alloc&) { const char* m = "out of memory"; reply(1, m, strlen(m)); }
  }
}
