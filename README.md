# PEAQC Data Repository

Data and code accompanying the PEAQC project. Contains MATLAB optimization code, generated encoding/decoding data, and Python/Jupyter notebooks for figure generation.

## Repository structure

```
PEAQC_data_repo/
├── matlab/                  # MATLAB optimization pipeline (see matlab/README.md)
├── Fock1/                   # Data: Fock |1⟩ environment for paper figure
├── Cat/                     # Data: Cat state environment for paper figure
├── SqCat/                   # Data: Squeezed Cat state environment for paper figure
├── fig3_optresults/         # Figure 3 notebooks
├── fig4_fig7_code/          # Figure 4 & 7 code
├── fig9_hexwithfockinfo/    # Figure 9 notebook
├── fig11_highfockfig/       # Figure 11 notebooks
├── wigner_visualization/    # Wigner function visualization notebooks
└── figures/                 # Final rendered figures (PDF)
```

---

## Data folders

Each environment type has three subfolders following the same structure:

| Subfolder | Contents |
|-----------|----------|
| `*_opt_mats/` | Optimized encoding density matrices (`.mat`), one per (η, run, iteration) |
| `*_opt_fids/` | Entanglement fidelity vs iteration CSVs, one per (η, run) |
| `*_coh_info/` | Coherent information vs η CSVs, one per run |

### Fock1/
Fock |1⟩ environment state. η grid: 0.025 steps from 0.025 to 0.475, plus 0.1/0.2/0.3/0.4. File naming: `fock1_r{run}_E{η×1000}_i{iter}`.

### Cat/
Cat state environment (α = 2.0). Same η grid. File naming: `cat_r{run}_a{α×10}_E{η×1000}_i{iter}` / `D{η×1000}` for decoding.

### SqCat/
Squeezed cat state environment (α = 1.5, z = 0.7). File naming: `sqcat_r{run}_a{α×10}_z7_E{η×1000}_i{iter}`.

---

## Code folders

### matlab/
MATLAB source for the full optimization pipeline. Loops over η, alternately optimizes encoding and decoding Choi matrices via CVX, and saves results to the data folders above. See [`matlab/README.md`](matlab/README.md) for full details.

**Requires:** MATLAB + [CVX](http://cvxr.com/cvx/)

### fig3_optresults/
Notebooks producing Figure 3: Wigner functions of optimal encodings (`allwignerplot.ipynb`) and coherent information / entanglement fidelity curves (`cohinfo+fid.ipynb`). See [`fig3_optresults/README.md`](fig3_optresults/README.md).

### fig4_fig7_code/
Python script (`compute_data_single_eta.py`) computing key quantities for the comb-state transduction channel at a fixed transmissivity η. Used to generate Figures 4 and 7.

### fig9_hexwithfockinfo/
Notebook producing Figure 9: coherent information for a hexagonal GKP encoding paired with low Fock environment states |n⟩ (n = 1–4) as a function of η. See [`fig9_hexwithfockinfo/README.md`](fig9_hexwithfockinfo/README.md).

### fig11_highfockfig/
Notebooks producing Figure 11: coherent information for high-Fock superposition environments and Poisson-approximated lower bounds. See [`fig11_highfockfig/README.md`](fig11_highfockfig/README.md).

### wigner_visualization/
Notebooks for visualizing Wigner functions of input states and optimized encodings/decodings across all three environment types. See [`wigner_visualization/README.md`](wigner_visualization/README.md).

---

## figures/
Final PDF figures: `Fig_3.pdf`, `Fig_4.pdf`, `Fig_9.pdf`, `Fig_10.pdf`, `Fig_11.pdf`.

---

## Requirements

**MATLAB:** CVX (optimization), standard toolboxes

**Python:**
```
numpy, scipy, matplotlib, pandas, qutip
```
