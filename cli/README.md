# Sextant command line (CUDA)

Molecular replacement → refinement → AI agent rounds → final refinement, from a shell, with no browser.

- **Same engines as the released pages.** `pages/mr.html` and `pages/refine.html` are the released Sextant MR and
  Sextant Refine. Their own code runs under Node.js in a headless DOM (jsdom): no Chromium, no WebGPU, no display.
- **GPU kernels in CUDA.** The eight WGSL compute shaders (six of MR, two of Refine) are rewritten as CUDA kernels in
  `native/sextant_kern.cu` and served to the engines through the same backend interface the pages use for WebGPU.
- **One source, two builds.** The same kernel bodies also build for CPU threads (`make host`), which is how they were
  checked against the pages' CPU reference where no GPU was available.

Not included yet: Sextant Process (images) and Sextant Build.

## Install (no root)

```bash
tar xzf sextant-cli-*.tar.gz && cd sextant-cli
bash install.sh
```

`install.sh` finds Node.js ≥ 18 (downloads it into this folder if missing), finds `nvcc`, builds `native/sextant-cuda`,
writes the `./sextant` launcher and runs the self-test. If `nvcc` is not on the PATH:

```bash
module load cuda                      # clusters
# or, in your own conda environment:
conda install -c nvidia cuda-nvcc cuda-cudart-dev cuda-libraries-dev
NVCC=/path/to/nvcc bash install.sh
```

## Use

```bash
./sextant info                         # kernels found and page versions
./sextant selftest                     # every kernel against the CPU reference

# full protocol: MR -> refine (5 cycles) -> agent (up to 10 rounds) -> refine -> bundle
./sextant run --mtz data.mtz --model af_model.pdb --seq target.fasta --plddt-reserve 70 --sample mtm_SG418 --out sg418

./sextant mr     --mtz data.mtz --model model.pdb --seq target.fasta
./sextant refine --mtz phased.mtz --model placed.pdb --seq target.fasta --rounds 5
```

| Option | Meaning |
|---|---|
| `--device auto\|cuda\|host\|js` | CUDA GPU, native CPU threads, or the pages' own JavaScript. Default: the best one built. |
| `--gpu N` | CUDA device index. |
| `--plddt-reserve X` | AlphaFold model: residues with pLDDT < X stay in the file at occupancy 0 (reserve); pLDDT becomes B. The model is never edited by sequence alignment. |
| `--rounds N`, `--threshold X` | Agent rounds (1–10, default 10) and acceptance confidence (default 0.6). `--no-agent` refines only. |
| `--cycles N` | Macrocycles of the first refinement (default 5). |
| `--out DIR`, `--sample NAME` | Output folder and file prefix. |
| `--verbose` | Page errors. `SEXTANT_TRACE=500 ./sextant …` prints every kernel call longer than 500 ms. |

Data may be an MTZ or a PDB structure-factor mmCIF (`-sf.cif`, also `.gz`); models PDB or mmCIF.

Output folder: `<sample>_mr.zip` (placed model, phased MTZ), `<sample>_refined_<date>.zip` (model, mmCIF, MTZ with map
coefficients, Table 1, report, the model after every agent round), `<sample>_final.pdb`, `<sample>_final.mtz` and
`<sample>_sextant.json` (every statistic and timing of the run).

## What runs where

| Step | Kernel | Where |
|---|---|---|
| \|Fm\|² grid of the model | `k_grid` | GPU |
| Rotation function | `k_rot` | GPU |
| Structure factors of a rotated model | `k_sf` | GPU |
| Translation function, pose refinement | `k_tf`, `k_pose` | GPU |
| F-calc for the phased MTZ | `k_fc` | GPU |
| Refinement: F-calc and gradients (direct summation, anisotropic) | `k_rffc`, `k_rfgrad` | GPU |
| Restraints, bulk solvent, scaling, minimiser, waters, maps (FFT), the agent's real-space trials and grid box | — | CPU (one thread; the pages' JavaScript) |

## Updating to a new Sextant release

Replace `pages/mr.html` and `pages/refine.html` with the new release. Nothing else changes as long as the backend
interfaces (`MR.createGPUBackend`, `RF.makeGPU`) and the page bridge (`window.__sxBridge`) keep their shape.

## Status

- Kernel bodies: all eight agree with the pages' CPU reference to better than 1 part in 10⁵ (CPU-thread build).
- CUDA build: written for `nvcc`, **not yet compiled or run on a GPU** by the author (no GPU where it was written).
  `bash install.sh` compiles it and runs the same self-test on the GPU; send the output if anything fails.

## Citing

If you use Sextant in published work, please cite:

> Godoy AS. *Sextant: open-source crystallographic software developed by an AI agent and
> validated against experimental data.* bioRxiv 2026.11.24.768798 (2026).
> doi:[10.64898/2026.11.24.768798](https://doi.org/10.64898/2026.11.24.768798)

## Licence

Free software under the GNU Affero General Public License v3.0; see `LICENSE` at the root of
the repository. Commercial licences without the AGPL obligations: licences@echolifesciences.com
