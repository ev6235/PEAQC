# Wigner Function Visualization Notebooks

These notebooks generate Wigner function phase-space plots and coherent-information
summaries for the transducer encoding/decoding optimization results. They're used to
explore optimization output and to produce figures for the paper / reviewer response.

## Start here

**`cat_sqcat_wignerplot.ipynb`** is the main notebook for the current analysis (Cat,
Squeezed Cat, and cross-family coherent information). It mirrors the structure of
`allwignerplot.ipynb` (the original Fock-only version) and extends it to Cat and
Squeezed Cat.

| Section | Content | Data |
|---|---|---|
| Cat state | 4x4 grid, rows = navg 1-4, cols = eta = 0.1/0.2/0.3/0.4 | `Save_Folder/Cat_navg{1-4}`, alpha=1.5 |
| Squeezed cat state | 4x4 grid, rows = navg 1-4, cols = eta = 0.1/0.2/0.3/0.4 | `Save_Folder/SqCat_navg{1-4}`, alpha=1.5, z=0.7 |
| Squeezed cat: z-sweep | 5x4 grid, rows = z in {0.3, 0.5, 0.7, 0.9, 1.1}, cols = eta | `Save_Folder/SqCat_navg3` only (navg fixed at 3) |
| Coherent information | I_c vs eta, one line per navg, for Fock + Cat + SqCat, floored at I_c >= 0 | `*_cohinf_*.csv` in each navg folder |

### Other notebooks in this folder

| Notebook | Visualizes | Status |
|---|---|---|
| `allwignerplot.ipynb` | Original Fock-only navg x eta grid (template `cat_sqcat_wignerplot.ipynb` was built from) | Working, reads from `Save_Folder` |
| `catencwigner.ipynb`, `catdecwigner.ipynb`, `fencwigner.ipynb`, `fdecwigner.ipynb`, `Sqaencwigner.ipynb`, `inputstates.ipynb` | Older single-state/single-panel Wigner plots | **Stale** — they reference `../CatRandEnc/`, `../FockRandEnc2/`, `../SqaCatRandEnc/`, none of which exist in this copy of the repo. Don't rely on these without fixing the paths first. |

## Data dependencies

Current notebooks (`allwignerplot.ipynb`, `cat_sqcat_wignerplot.ipynb`) read directly from
`../matlab/Save_Folder/{Fock1,Cat,SqCat}_navg{1-4}/`. Run the MATLAB sweeps in `../matlab/Runner_Scripts/`
first if you need to regenerate this data (see status below for what's already been run).

Kernel: use the `transduqtion-conda` Jupyter kernel (`/Users/evelynvoss/Documents/MATLAB/transduqtion_optimization/.conda/bin/python`) —
it has qutip/scipy/matplotlib installed; the plain `python3` on PATH does not.

## Status

- Fock: full navg 1-4 x exact-eta sweep, pre-existing.
- Cat: full navg 1-4 x exact-eta (0.1/0.2/0.3/0.4) sweep for alpha in {1.5, 2.0, 2.5}, completed via `catrun_fill.m` (one-off, since the original `catrun.m` sweep only ever hit offset eta values like 0.125/0.225/...). Coherent info for the new exact-eta points was backfilled via `coh_info_cat_fill.m`. Only alpha=1.5 is currently plotted in the notebook.
- Squeezed cat: `sqcatrun.m` was rewritten to sweep navg 1-4 x exact eta (previously hardcoded to a single navg=3, and didn't even save into per-navg folders). Full navg 1-4 sweep completed at z=0.7. A separate z-sweep (z in {0.3, 0.5, 0.7, 0.9, 1.1}, navg=3 fixed) also exists in `SqCat_navg3`, matching the z-sweep used in `../fig3_optresults/cohinfo+fid.ipynb`.
- Every cell in `cat_sqcat_wignerplot.ipynb` was validated against the real data via a standalone script during development, but **the notebook file itself has not yet been executed/opened in Jupyter** — see To-Do below.

## To-Do

- [ ] **Run `cat_sqcat_wignerplot.ipynb` for real in Jupyter** (Run All, `transduqtion-conda` kernel). Every cell was checked via an external test script during development, but the `.ipynb` itself still has empty outputs, and none of its target files have been written yet:
  - `PRX_Comments/cat_navg_comparison.png`
  - `PRX_Comments/sqcat_navg_comparison.png`
  - `PRX_Comments/sqcat_zsweep_comparison.png`
  - `PRX_Comments/cat_sqcat_cohinfo.png`
- [ ] Decide whether to add a **z-sweep coherent-information plot** (I_c vs eta, one line per z) to pair with the z-sweep Wigner grid — the data already exists (`SqCat_navg3/sqcat_cohinf_r1_z{3,5,7,9,11}_a15.csv`), it just isn't plotted yet.
- [ ] Cat data exists for **alpha = 2.0 and 2.5** (full navg x exact-eta sweep) but isn't shown anywhere in `cat_sqcat_wignerplot.ipynb` — only alpha=1.5 is plotted. Add an alpha-comparison grid/plot if useful, similar to the z-sweep for squeezed cat.
- [ ] The z-sweep section only shows Wigner functions; there's no **fidelity (OptVal) vs eta** plot for it, unlike the navg sweep which has a fidelity+coherent-info companion in `../fig3_optresults/cohinfo+fid.ipynb`. Consider adding one if it's useful for the response.
- [ ] **Git housekeeping**: `matlab/Save_Folder/` (all sweep `.mat`/`.csv` output) and this directory's two newest notebooks (`allwignerplot.ipynb`, `cat_sqcat_wignerplot.ipynb`) are currently untracked in git. Decide whether `Save_Folder` should be `.gitignore`d (it's large, regeneratable data) or committed, and add the new notebooks if this repo tracks notebooks.
- [ ] Note only, no action needed: the legacy dataset at `../SqCat/sqcat_opt_mats` (single z=0.7, mixed alpha, no navg structure) is superseded by `Save_Folder/SqCat_navg*` for this analysis, but it's still read by `../fig3_optresults/allwignerplot.ipynb` — don't delete it.
