# Sextant

Open-source software for macromolecular crystallography: data processing, molecular
replacement, automated model building, refinement, ligand discovery and batch analysis —
running in the browser, on the GPU.

Sextant was developed by an AI agent and validated against experimental data. The suite
covers the path from diffraction images to a refined, ligand-bound model.

## Instruments

| | what it does |
|---|---|
| **Process** | integration and scaling of diffraction images |
| **MR** | molecular replacement |
| **Build** | automated chain tracing |
| **Refine** | reciprocal-space refinement |
| **Refine EM** | real-space refinement for cryo-EM |
| **Phasing** | anomalous (SAD) phasing |
| **Events** | PanDDA-style event maps for weak binders, with ligand fitting |
| **Batch** | many datasets at once: MR → refinement → ligand |
| **Survey** | re-analysis of deposited ligands |
| **Cloud** | pharmacophore probability clouds from fragment ensembles |
| **Beamline Summary** | follow and process a collection as it happens |
| **Pipeline** | Process, MR, Build and Refine in one page, with the decision flow |

## Layout

```
web/          the instruments — one self-contained page each, served as static files
site/         landing page, licence page and notices
cli/          the Sextant command-line tool (Node.js + CUDA host)
events-cli/   the Events command-line tool
DEPLOY.md     how to serve the suite
```

Each instrument is a single HTML file with its markup, styles and script inline. There is
no build step and no server component: copy `web/` behind any static web server and it
runs. `DEPLOY.md` has the details.

The command-line tools need Node.js; `cli/native/` builds a small CUDA host for the GPU
kernels. See `cli/README.md`.

## Results open in Sextant

The tools write their own restore files — an Events job plus its map boxes, a refinement
project — so a result reopens in the instrument that produced it rather than in a separate
viewer.

## Licence

Sextant is free software under the **GNU Affero General Public License, version 3**
(`LICENSE`). If you run a modified version for other users over a network, the AGPL
requires you to offer them its source.

Commercial licences without the AGPL obligations are available from Echo Life Sciences:
**licences@echolifesciences.com**.

Third-party components and data carry their own terms; see `THIRD_PARTY_NOTICES.txt`.

## Citing

A manuscript describing Sextant and its validation against experimental data is in
preparation. Until it appears, please cite this repository.
