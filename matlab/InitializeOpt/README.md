# Root-Level Data Files

Pre-computed quantum states, initial encoding conditions, and optimization results used across the MATLAB scripts and Jupyter notebooks.

## `states/` — Quantum State Density Matrices

Pre-computed density matrices used as inputs to the optimization or directly by analysis notebooks.

| Files | Description |
|---|---|
| `cat_plus_{15,20,25,30,35,40}.mat` | Even cat state density matrices for α = 1.5, 2.0, 2.5, 3.0, 3.5, 4.0 |
| `cat_minus_{15,20,25,30,35,40}.mat` | Odd cat state density matrices for the same α values |
| `catstate3.mat`, `catstate5.mat` | Cat state density matrices (alternative parameterization) |
| `rho_plus.mat`, `rho_minus.mat` | General cat codeword density matrices |
| `rho.mat`, `rho1.mat`, `rho2.mat` | General-purpose density matrices |
| `squeezex.mat` | Squeezed vacuum state density matrix |

**Loaded by:** `randenc_catopt.m`, `fidcat_prot.m`, `cattest.m`, and Wigner visualization notebooks.

## `encodings/` — Initial Encoding/Decoding Choi Matrices

Starting points and initialization files for the iterative optimization runs.

| Files | Description |
|---|---|
| `frandenc_CE0.mat` | Initial random Fock encoding Choi matrix (reference) |
| `frandenc_r{1,2,3}_CE0.mat` | Initial encoding Choi matrices for runs 1–3 |
| `frandenc_r{1,2,3}_rhoCE0.mat` | Corresponding initial environment density matrices |
| `frandenc_rhoCE0.mat` | General initial environment density matrix |
| `purrho0_r{1,2,3}.mat` | Initial pure-state optimization conditions for runs 1–3 |
| `testpurrho0_r{1,3}.mat` | Test versions of pure-state initial conditions |
| `CD_r1_i5.mat` | Decoding Choi matrix (run 1, iteration 5) |
| `CE_r1_i5.mat` | Encoding Choi matrix (run 1, iteration 5) |

**Loaded by:** `loadCE.m`, `randenc_fockopt.m`, `puropt.m`, `purinitprot.m`.


---

> **Note on MATLAB paths:** All MATLAB scripts in `../matlab/` reference these files with paths like `../data/states/cat_plus_15.mat`, assuming scripts are run from the `matlab/` working directory.