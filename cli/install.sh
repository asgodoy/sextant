#!/usr/bin/env bash
# Sextant command line — set-up without root. Run from the unpacked folder:  bash install.sh
# It checks Node.js (>= 18; fetched into this folder if missing), builds the CUDA kernels with nvcc and runs the self-test.
set -u
cd "$(dirname "$0")"
say() { printf '\n== %s\n' "$*"; }

say "Node.js"
NODE=""
if command -v node >/dev/null 2>&1 && [ "$(node -p 'process.versions.node.split(".")[0]')" -ge 18 ]; then NODE="$(command -v node)"; fi
if [ -z "$NODE" ] && [ -x ./node/bin/node ]; then NODE="$PWD/node/bin/node"; fi
if [ -z "$NODE" ]; then
  V=v22.11.0; A=$(uname -m); case "$A" in x86_64) A=x64;; aarch64) A=arm64;; esac
  echo "No Node.js >= 18 found; downloading Node $V into ./node (no root needed)…"
  (curl -fsSL "https://nodejs.org/dist/$V/node-$V-linux-$A.tar.xz" -o node.tar.xz || wget -q "https://nodejs.org/dist/$V/node-$V-linux-$A.tar.xz" -O node.tar.xz) \
    && mkdir -p node && tar -xJf node.tar.xz -C node --strip-components=1 && rm -f node.tar.xz && NODE="$PWD/node/bin/node"
fi
[ -n "$NODE" ] || { echo "Could not get Node.js. Install Node >= 18 (e.g. with nvm or conda) and run this again."; exit 1; }
echo "Node: $NODE ($("$NODE" -v))"

say "CUDA compiler (nvcc)"
NVCC="${NVCC:-}"
if [ -z "$NVCC" ]; then
  for c in "$(command -v nvcc 2>/dev/null)" /usr/local/cuda/bin/nvcc /usr/local/cuda-*/bin/nvcc /opt/cuda/bin/nvcc "${CUDA_HOME:-/nonexistent}/bin/nvcc" "${CONDA_PREFIX:-/nonexistent}/bin/nvcc" /usr/lib/nvidia-cuda-toolkit/bin/nvcc; do
    [ -n "$c" ] && [ -x "$c" ] && { NVCC="$c"; break; }
  done
fi
command -v nvidia-smi >/dev/null 2>&1 && nvidia-smi --query-gpu=index,name,memory.total,driver_version --format=csv,noheader || echo "nvidia-smi not found: is there an NVIDIA GPU with its driver on this machine?"
if [ -n "$NVCC" ]; then
  echo "nvcc: $NVCC ($("$NVCC" --version | tail -1))"
  if make -C native NVCC="$NVCC" sextant-cuda; then echo "CUDA kernels built."; else echo "The CUDA build failed: send the lines above."; fi
else
  cat <<'T'
nvcc was not found. Without root, either
  module load cuda            (clusters: see `module avail cuda`), or
  conda install -c nvidia cuda-nvcc cuda-cudart-dev cuda-libraries-dev     (into your own conda environment),
then run:  NVCC=/path/to/nvcc bash install.sh
T
fi

say "CPU-thread kernels (fallback and reference)"
if command -v g++ >/dev/null 2>&1; then make -C native host >/dev/null 2>&1 && echo "Built native/sextant-host." || echo "g++ build failed (not needed when the CUDA kernels work)."; else echo "g++ not found (not needed when the CUDA kernels work)."; fi

say "Launcher"
cat > sextant <<EOF
#!/usr/bin/env bash
exec "$NODE" --max-old-space-size=8192 "$PWD/bin/sextant" "\$@"
EOF
chmod +x sextant
echo "Created ./sextant  (add $PWD to your PATH, or call it by its full path)"

say "Self-test"
./sextant info
if [ -x native/sextant-cuda ]; then ./sextant selftest --device cuda; elif [ -x native/sextant-host ]; then ./sextant selftest --device host; fi
