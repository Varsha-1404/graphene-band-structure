import csv
import os
import numpy as np
import matplotlib.pyplot as plt


def load_dirac_csv(path):
    ns = []
    rs = []
    with open(path, "r", encoding="utf-8-sig") as f:
        reader = csv.reader(f)
        next(reader)
        for row in reader:
            if len(row) >= 2 and row[0].strip() != "":
                ns.append(float(row[0]))
                rs.append(float(row[1]))
    return np.array(ns), np.array(rs)


def fit_puddle_model(n, r):
    best_err = 1e30
    best_params = (0.0, 1.0, 0.1)
    for n0 in np.linspace(0.02, 0.40, 77):
        x = 1.0 / np.sqrt(n * n + n0 * n0)
        A = np.vstack([x, np.ones_like(x)]).T
        coeff, _, _, _ = np.linalg.lstsq(A, r, rcond=None)
        if coeff[0] <= 0 or coeff[1] < 0:
            continue
        pred = coeff[0] * x + coeff[1]
        err = float(np.mean((r - pred) ** 2))
        if err < best_err:
            best_err = err
            best_params = (float(coeff[1]), float(coeff[0]), float(n0))
    return best_params, float(np.sqrt(best_err))


def main():
    n, r = load_dirac_csv("data/graphene_dirac_peak.csv")
    idx_peak = int(np.argmax(r))
    n_dirac = float(n[idx_peak])
    n_shift = n - n_dirac

    (r_min, scale_a, n0), rmse_puddle = fit_puddle_model(n_shift, r)
    r_puddle = r_min + scale_a / np.sqrt(n_shift * n_shift + n0 * n0)

    n_safe = np.where(np.abs(n_shift) < 0.08, np.nan, n_shift)
    r_ideal = r_min + scale_a / np.abs(n_safe)

    mask_far = np.abs(n_shift) > 0.3
    rmse_ideal_far = float(np.sqrt(np.mean((r[mask_far] - (r_min + scale_a / np.abs(n_shift[mask_far]))) ** 2)))
    rmse_puddle_far = float(np.sqrt(np.mean((r[mask_far] - r_puddle[mask_far]) ** 2)))

    os.makedirs("results", exist_ok=True)
    with open("results/experiment_comparison.csv", "w") as f:
        f.write("metric,value\n")
        f.write(f"n_points,{len(n)}\n")
        f.write(f"dirac_peak_resistance_ohm,{float(r[idx_peak]):.4f}\n")
        f.write(f"min_resistance_ohm,{float(np.min(r)):.4f}\n")
        f.write(f"dirac_center_offset,{n_dirac:.4f}\n")
        f.write(f"fit_R_bg_ohm,{r_min:.4f}\n")
        f.write(f"fit_n0_puddle,{n0:.4f}\n")
        f.write(f"rmse_puddle_all_ohm,{rmse_puddle:.4f}\n")
        f.write(f"rmse_ideal_far_ohm,{rmse_ideal_far:.4f}\n")
        f.write(f"rmse_puddle_far_ohm,{rmse_puddle_far:.4f}\n")

    order = np.argsort(n_shift)
    os.makedirs("figures", exist_ok=True)
    fig, ax = plt.subplots(figsize=(8.8, 5.2))

    ax.plot(n_shift[order], r[order], ".", color="#1f77b4", markersize=3.5, alpha=0.75, label="Measured graphene device (lab data)")
    ax.plot(n_shift[order], r_ideal[order], "--", color="#2ca02c", linewidth=1.9, label="Ideal clean limit (diverges at n = 0)")
    ax.plot(n_shift[order], r_puddle[order], "-", color="#d62728", linewidth=2.0, label=f"With disorder puddle n0 = {n0:.3f} (RMSE = {rmse_puddle:.1f} ohm)")

    ax.set_ylim(0, 620)
    ax.set_xlabel("Carrier density relative to Dirac peak (CSV units)")
    ax.set_ylabel("Resistivity (ohms)")
    ax.set_title("Graphene Dirac Peak: Ideal Clean Theory vs Measured Device (Zenodo 10.5281/zenodo.10627146)")
    ax.legend(loc="upper right", fontsize=8.5)
    ax.grid(True, alpha=0.3)

    inset = ax.inset_axes([0.08, 0.42, 0.30, 0.44])
    zoom = np.abs(n_shift) <= 0.35
    oz = np.argsort(n_shift[zoom])
    inset.plot(n_shift[zoom][oz], r[zoom][oz], ".", color="#1f77b4", markersize=4.0, alpha=0.8)
    inset.plot(n_shift[zoom][oz], r_ideal[zoom][oz], "--", color="#2ca02c", linewidth=1.6)
    inset.plot(n_shift[zoom][oz], r_puddle[zoom][oz], "-", color="#d62728", linewidth=1.6)
    inset.set_xlim(-0.35, 0.35)
    inset.set_ylim(0, 600)
    inset.set_title("Zoom near Dirac point", fontsize=8)
    inset.tick_params(labelsize=7)
    inset.grid(True, alpha=0.3)

    fig.tight_layout()
    fig.savefig("figures/theory_vs_experiment.png", dpi=180, bbox_inches="tight")
    plt.close(fig)

    assert len(n) > 500
    print(f"comparison passed: points={len(n)}, R_peak={r[idx_peak]:.2f} ohm, R_min={np.min(r):.2f} ohm")
    print(f"fit: R_bg={r_min:.2f} ohm, n0={n0:.3f}, RMSE(all)={rmse_puddle:.2f} ohm, RMSE(far ideal)={rmse_ideal_far:.2f} ohm")


if __name__ == "__main__":
    main()
