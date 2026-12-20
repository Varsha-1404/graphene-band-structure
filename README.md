# Graphene Band Structure and 1D Tight-Binding Chain

This project computes and plots the energy bands of 2D graphene using a simple nearest-neighbor tight-binding 2x2 matrix in Python (`t = 2.7 eV`, `a = 2.46 A`). It also compares pristine graphene with sublattice symmetry-broken graphene and shows how unequal bond hoppings open a band gap in a 1D chain.

## What it does and how it works

- `graphene_bands.py` builds the 2x2 Hamiltonian `H(k)` at each wavevector `(kx, ky)` and diagonalizes it with `np.linalg.eigvalsh`. It samples a 121 x 121 surface grid for the 3D Dirac cones, walks the high-symmetry path `Gamma -> M -> K -> Gamma` for both `delta = 0.0 eV` (pristine) and `delta = 0.5 eV` (symmetry breaking), and compares a 1D uniform chain (`t1 = t2 = 1.0 eV`) with a dimerized chain (`t1 = 1.0 eV`, `t2 = 1.6 eV`). It saves the gaps in `results/band_summary.csv` and checks the exact values at `Gamma`, `M` and `K`.
- `plots.py` saves the 3D surface plot, the high-symmetry band plot, and the 1D chain comparison in `figures/`.

## How to run

Install numpy and matplotlib:
```bash
pip install -r requirements.txt
```

Run the simulation and make the plots:
```bash
python graphene_bands.py
```

## Results

![Graphene Dirac Cones](figures/graphene_dirac_cones.png)

![Graphene Band Path](figures/graphene_band_path.png)

![1D Chain Gap Comparison](figures/chain_1d_gap.png)

Pristine graphene reaches `+-8.10 eV` at `Gamma`, `+-2.70 eV` at `M`, and touches at `E = 0` at the `K` point (gap `2.66e-15 eV`), forming linear Dirac cones. Adding a sublattice potential `+-delta` (`delta = 0.5 eV`) breaks the symmetry and opens a `1.000 eV` band gap at `K`. In the 1D model, equal hoppings give no gap (`2.45e-16 eV`), while unequal hoppings (`t1 = 1.0`, `t2 = 1.6 eV`) open a `1.200 eV` gap.
