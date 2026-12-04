# Sextant Events — command line

PanDDA-style analysis of a fragment-screening campaign from a shell, with no browser: Z-maps, events, background
density correction (BDC), event maps, sites and ligand fits. It runs the same code as the Sextant Events page
(`pages/events.html`, Sextant Events 0.4.4.0): the analysis (`EV.analyse`), map sampling, Z-maps and the ligand fit are
taken from the page unchanged (`build-core.js` → `lib/core.js`); Node worker threads replace the page's Web Workers.

## Install (no root)

```bash
tar xzf sextant-events-cli-*.tar.gz && cd sextant-events-cli
bash install.sh          # finds Node.js >= 18 or downloads it into ./node; writes the ./sextant-events launcher
```

## Use

```bash
./sextant-events --dir NSP15_dimple --out NSP15_events --preset weak --workers 16
./sextant-events --dir mac1_P43 --ligands compounds/ --apo-pattern DMSO --apo-only
```

The campaign folder holds one sub-folder per data set with the refined apo model and its map coefficients, chosen as
the page does (`dimple.pdb` / `dimple.mtz` first). A PDB structure-factor mmCIF (`-sf.cif`, also `.gz`) is accepted in
place of the MTZ. The soaked compound is read from the sub-folder (`.cif` restraints, `.sdf`/`.mol`, or a ligand `.pdb`)
or from `--ligands` (matched to the data set by file name; a single file is used for every data set).

| Option | Meaning |
|---|---|
| `--preset standard\|weak\|veryweak` | event thresholds (Z cut-off, peak, volume) as in the page; `--zcut --zpeak --vmin` override |
| `--apo-pattern RE`, `--apo-only`, `--apo-list FILE` | which data sets form the ground state |
| `--no-fit`, `--fit-top N` | ligand fitting off, or the number of best events fitted per data set (default 6) |
| `--max-events N` | events kept per data set (default 20) |
| `--maps all\|top N\|none` | CCP4 event and Z maps written (default: all when ≤ 300 events, else the top 100) |
| `--figure N` | PDF figure of the N best events (default 200; 0 = none) |
| `--workers N` | worker threads (default: cores − 1) |
| `--limit N` | only the first N data sets |

## Output

`events.csv` (same columns as the page's export), `sites.csv`, `datasets.csv` (filters, shell, ground state, noise),
`<job>_events_figure.pdf`, `sextant-events-job.json` (settings, timings, every event), `sextant-events.log`, and per data
set: the model in the reference frame (`*_aligned.pdb`), `*-event_N_1-BDC_x.xx_map.ccp4`, `*-event_N_z_map.ccp4`, the
fitted ligand (`*_ligand.pdb`) and the model with the ligand (`*_model.pdb`), ready for Coot.

## Speed

40 NSP15 data sets (1.8–3.0 Å, 1.03 M grid points): 5.0 min on 2 CPU threads (312 events, 147 ligand fits). Map
sampling, Z-maps and ligand fits are spread over the threads, so a 32-core server should do the whole 500-data-set
campaign in well under an hour. The page's Z-map step can run on the GPU (WebGPU); here it runs on CPU threads.

## Updating

Replace `pages/events.html` with a new Sextant Events release and run `node build-core.js`.

## Citing

If you use Sextant in published work, please cite:

> Godoy AS. *Sextant: open-source crystallographic software developed by an AI agent and
> validated against experimental data.* bioRxiv 2026.11.24.768798 (2026).
> doi:[10.64898/2026.11.24.768798](https://doi.org/10.64898/2026.11.24.768798)

## Licence

Free software under the GNU Affero General Public License v3.0; see `LICENSE` at the root of
the repository. Commercial licences without the AGPL obligations: licences@echolifesciences.com
