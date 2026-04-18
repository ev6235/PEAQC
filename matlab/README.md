# matlab

MATLAB source code for the PEAQC encoding optimization pipeline. Covers three environment-state types — Fock |f⟩, Cat, and Squeezed Cat — and computes both optimized encodings (via CVX) and their coherent information.

**Working directory:** All scripts use relative save paths of the form `../FolderName/`. Run MATLAB with `matlab/` as the working directory, or use the runner scripts which set paths automatically via `addpath`.

**External dependency:** [CVX](http://cvxr.com/cvx/) is required for all optimization functions.

---

## Folder structure

```
matlab/
├── Runner_Scripts/          # Top-level entry points
├── Optimization_Protocols/  # CVX optimization loops
├── Coherent_Information/    # Post-optimization I_c calculation
├── Operators_States_Matrices/  # States, operators, and utilities
└── Operations/              # Save helpers and superoperator tools
```

---

## Runner_Scripts

Top-level scripts that loop over η values and call the optimization or coherent-information functions. Run these to reproduce the data.

| Script | Description |
|--------|-------------|
| `fockrun.m` | Optimizes encodings for Fock \|f_no⟩ environment; loops over η ∈ {0.1·i + 0.025·p} for i=0:4, p=1:3 |
| `catrun.m` | Optimizes encodings for Cat environment (α = 2.0); same η grid |
| `sqcatrun.m` | Optimizes encodings for Squeezed Cat environment (α = 1.5, z = 0.7); same η grid |
| `coh_info_run.m` | Computes coherent information for all three environment types over the same η grid |

---

## Optimization_Protocols

CVX-based optimization functions called by the runner scripts. Each alternates between optimizing the encoding (C_E) and decoding (C_D) Choi matrices.

| Function | Signature | Description |
|----------|-----------|-------------|
| `randenc_fockopt.m` | `(n, d, n_avg, eta, r, f_no)` | Full optimization loop for Fock environment |
| `randenc_catopt.m` | `(n, d, n_avg, alpha, eta, r)` | Full optimization loop for Cat environment |
| `randenc_sqcatopt.m` | `(n, d, n_avg, alpha, z, eta, r)` | Full optimization loop for Squeezed Cat environment |
| `enc_optC_Dprot.m` | `(n, d, T_E, T_N)` | CVX step: optimizes decoding Choi matrix C_D |
| `fenc_optC_Eprot.m` | `(n, d, n_avg, T_D, T_N, a, x, t, f_no)` | CVX step: optimizes Fock encoding Choi matrix C_E |
| `cenc_optC_Eprot.m` | `(n, d, n_avg, T_D, T_N, a, x, t, alpha)` | CVX step: optimizes Cat encoding Choi matrix C_E |
| `sqcenc_optC_Eprot.m` | `(n, d, n_avg, T_D, T_N, a, x, t, alpha, z)` | CVX step: optimizes Squeezed Cat encoding Choi matrix C_E |

**Parameters:** `n` = Fock cutoff dimension; `d` = qubit input dimension (2); `n_avg` = average photon number constraint; `eta` = channel transmission efficiency; `r` = run index; `f_no` = Fock environment state number; `alpha` = cat amplitude; `z` = squeeze parameter.

---

## Coherent_Information

Functions that load the optimized encoding from disk, compute the output state through the beamsplitter unitary, and calculate coherent information I_c = H(N) − H(N_c).

| Function | Signature | Description |
|----------|-----------|-------------|
| `coh_info_fock.m` | `(eta, r, f_no)` | I_c for Fock environment |
| `coh_info_cat.m` | `(eta, r, alpha, n)` | I_c for Cat environment |
| `coh_info_sqcat.m` | `(eta, r, alpha, n)` | I_c for Squeezed Cat environment (z = 0.7) |

Each function saves a row to a CSV file in the corresponding data folder.

---

## Operators_States_Matrices

State constructors, quantum operators, partial traces, and random initial encoding generators.

| Function | Description |
|----------|-------------|
| `U_op.m` | Beamsplitter unitary U(η) via matrix exponential |
| `U_1.m` / `U_2.m` | Partial unitaries extracted from U |
| `a_op.m` | Bosonic annihilation operator in Fock basis |
| `num_op.m` | Number operator n̂ |
| `cat_fock.m` | Cat state vector in Fock basis |
| `cat_fock_density.m` | `(alpha, Nmax, parity)` — Cat state density matrix |
| `cat_fock_squeezed.m` | `(alpha, Nmax, parity, z)` — Squeezed cat state density matrix |
| `jvec.m` | Vectorization utility (vec operator) |
| `env_choi.m` | Environment Choi matrix |
| `rptr1.m` / `rptr2.m` | Partial trace over subsystem 1 / subsystem 2 |
| `rand_choi_en.m` | Generates a random encoding Choi matrix |
| `randrhoCE.m` | Generates and saves a random initial encoding density matrix |
| `frandrhoCE.m` | Same for Fock environment |
| `crandrhoCE.m` | Same for Cat environment |
| `sqcrandrhoCE.m` | Same for Squeezed Cat environment |

---

## Operations

Save helpers and the Choi-to-superoperator conversion.

| Function | Description |
|----------|-------------|
| `fenvsave_rho.m` | Saves encoding (rhoCE) and decoding (rhoCD) matrices for Fock environment |
| `cenvsave_rho.m` | Same for Cat environment |
| `sqcenvsave_rho.m` | Same for Squeezed Cat environment |
| `choi_to_sup.m` | Converts a Choi matrix to its superoperator representation |
