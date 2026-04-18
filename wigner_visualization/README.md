# Wigner Function Visualization Notebooks

These notebooks generate Wigner function phase-space plots for various encoding and decoding states. They are used for exploring and visualizing the optimization results, and produced intermediate figures used in the paper.

| Notebook | Visualizes |
|---|---|
| `catencwigner.ipynb` | Cat state encoding Wigner functions |
| `catdecwigner.ipynb` | Cat state decoding Wigner functions |
| `fencwigner.ipynb` | Fock state encoding Wigner functions |
| `fdecwigner.ipynb` | Fock state decoding Wigner functions |
| `Sqaencwigner.ipynb` | Squeezed cat encoding Wigner functions |
| `inputstates.ipynb` | Input state visualization (Fock, cat, squeezed cat) |

## Data dependencies

These notebooks load optimized density matrices (`.mat` files) from the data directories:
- `../CatRandEnc/*.mat`
- `../FockRandEnc2/*.mat`
- `../SqaCatRandEnc/*.mat`

Run the MATLAB optimization scripts first (see `../matlab/`).s
