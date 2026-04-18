# fig3_optresults

Notebooks that generate the two panels of Figure 3: Wigner functions of optimal encodings and the corresponding coherent information / entanglement fidelity curves, across three environment-state types (Fock |1⟩, Cat, Squeezed Cat).

## Notebooks

### `allwignerplot.ipynb`
Produces a 3×4 grid of Wigner functions for the optimized encoding states.

- **Rows:** environment type — Fock |1⟩, Cat (α = 1.5), Squeezed Cat (α = 1.5, z = 0.7)
- **Columns:** transmission efficiency η = 0.1, 0.2, 0.3, 0.4
- Loads the final-iteration encoding matrix (`i = 150`, run `r = 1`) from each environment's `*_opt_mats/` folder.

**Data dependencies**

| Row | Path pattern |
|-----|-------------|
| Fock \|1⟩ | `../Fock1/fock1_opt_mats/fock1_r{r}_E{E}_i{i}.mat` |
| Cat | `../Cat/cat_opt_mats/cat_r{r}_a15_E{E}_i{i}.mat` |
| Squeezed Cat | `../SqCat/sqcat_opt_mats/sqcat_r{r}_a15_z7_E{E}_i{i}.mat` |

where `E` = η × 1000 (e.g. η = 0.1 → E = 100).

---

### `cohinfo+fock.ipynb`
Produces a two-panel figure:

- **Top panel:** Entanglement fidelity F vs η (from `*_opt_fids/` CSVs, column `OptVal`)
- **Bottom panel:** Coherent information I_c vs η (from `*_coh_info/` CSVs)

Fidelity is plotted over η ∈ {0.025, 0.050, …, 0.475}; coherent information uses the values available in each CSV.

**Data dependencies**

| Environment | Coherent info | Fidelity template |
|-------------|--------------|-------------------|
| Fock \|1⟩ | `../Fock1/fock1_coh_info/fock1_cohinf_r1.csv` | `../Fock1/fock1_opt_fids/fock1_{E}optval_r1.csv` |
| Cat | `../Cat/cat_coh_info/cat_cohinf_r1_a15.csv` | `../Cat/cat_opt_fids/cat_15_{E}optval_r1.csv` |
| Squeezed Cat | `../SqCat/sqcat_coh_info/sqcat_cohinf_r1_z7_a15.csv` | `../SqCat/sqcat_opt_fids/sqcat_r1_a15_z7_{E}E.csv` |

## Requirements

```
numpy
matplotlib
scipy
qutip
pandas
```
