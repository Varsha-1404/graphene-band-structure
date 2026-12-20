# Graphene Band Structure and Dirac Peak Analysis

This project computes the energy bands of 2D graphene using a simple nearest-neighbor tight-binding 2x2 matrix in Python (`t = 2.7 eV`, `a = 2.46 A`), compares pristine graphene with symmetry-broken gapped graphene and a 1D dimerized chain, and then compares the ideal Dirac-point limit against real measured graphene resistivity data.

## What it does and how it works

- `graphene_bands.py` builds the 2x2 Hamiltonian `H(k)` at each `(kx, ky)` and diagonalizes it with `np.linalg.eigvalsh`. It samples a 121 x 121 surface grid for the Dirac cones, walks `Gamma -> M -> K -> Gamma` for `delta = 0.0 eV` (pristine) and `delta = 0.5 eV` (symmetry breaking), and compares a 1D uniform chain (`t1 = t2 = 1.0 eV`) with a dimerized chain (`t1 = 1.0 eV`, `t2 = 1.6 eV`).
- `plots.py` saves the 3D Dirac cones, high-symmetry band plot, and 1D chain gap comparison in `figures/`.
- `compare_experiment.py` compares real graphene resistivity measurements across the Dirac point (`data/graphene_dirac_peak.csv`, 1,001 points) against the ideal clean limit (`R = R_bg + A / |n|`, which diverges at `n = 0`) and a simple disorder-puddle model (`R = R_bg + A / sqrt(n^2 + n0^2)`).

## Data source

Real experimental graphene transport data (`data/graphene_dirac_peak.csv`, originally `Figure 1b-Dirac peak.csv`) are from Barajas-Aguilar et al., *Data for Electrically driven amplification of terahertz acoustic waves in graphene*, Zenodo, DOI: `10.5281/zenodo.10627146` (CC BY 4.0).

## How to run

Install numpy and matplotlib:
```bash
pip install -r requirements.txt
```

Run the tight-binding band structure simulation:
```bash
python graphene_bands.py
```

Run the theory vs real lab graphene comparison:
```bash
python compare_experiment.py
```

## Results

![Graphene Dirac Cones](figures/graphene_dirac_cones.png)

![Graphene Band Path](figures/graphene_band_path.png)

![1D Chain Gap Comparison](figures/chain_1d_gap.png)

Pristine graphene hits `+-8.10 eV` at `Gamma`, `+-2.70 eV` at `M`, and touches at `E = 0` at `K` (gap `2.66e-15 eV`). Adding a sublattice potential `+-delta` (`delta = 0.5 eV`) opens a `1.000 eV` band gap. In 1D, equal hoppings give no gap (`2.45e-16 eV`), while unequal hoppings (`t1 = 1.0`, `t2 = 1.6 eV`) open a `1.200 eV` gap.

### Theory vs Practical Lab Data

![Theory vs Experiment](figures/theory_vs_experiment.png)

In ideal clean graphene, the density of states vanishes at `n = 0`, so simple `1 / |n|` resistivity shoots upward at the Dirac point. In the real measured graphene device (`1,001` points), charge puddles and disorder keep the peak finite at **`462.64 ohms`** (minimum **`7.26 ohms`** away from the Dirac point). Adding a small residual carrier density (`n0 = 0.025` in the source CSV units, `R_bg = 5.37 ohms`) fits the full measured curve with **`RMSE = 9.39 ohms`**. *(Axis uses the numeric scale directly from the source CSV, whose header reads `Carrier density (1/cm^2)`.)*
