import os
import numpy as np
import matplotlib.pyplot as plt


def plot_dirac_cones(KX, KY, Em, Ep):
    os.makedirs("figures", exist_ok=True)
    fig = plt.figure(figsize=(8.5, 6.5))
    ax = fig.add_subplot(111, projection="3d")

    ax.plot_surface(KX, KY, Ep, cmap="coolwarm", alpha=0.88, linewidth=0, antialiased=True)
    ax.plot_surface(KX, KY, Em, cmap="coolwarm", alpha=0.88, linewidth=0, antialiased=True)

    ax.set_xlabel("kx (1/A)")
    ax.set_ylabel("ky (1/A)")
    ax.set_zlabel("Energy (eV)")
    ax.set_title("Graphene 2D Band Structure and Dirac Cones (t = 2.7 eV)")
    ax.view_init(elev=20, azim=35)

    fig.tight_layout()
    fig.savefig("figures/graphene_dirac_cones.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


def plot_band_path(dist, Em_0, Ep_0, Em_d, Ep_d, ticks):
    os.makedirs("figures", exist_ok=True)
    fig, ax = plt.subplots(figsize=(8.5, 5.5))

    ax.plot(dist, Ep_0, color="#1f77b4", linewidth=2.0, label="Pristine graphene (delta = 0 eV)")
    ax.plot(dist, Em_0, color="#1f77b4", linewidth=2.0)
    ax.plot(dist, Ep_d, color="#d62728", linewidth=1.8, linestyle="--", label="Gapped graphene (delta = 0.5 eV)")
    ax.plot(dist, Em_d, color="#d62728", linewidth=1.8, linestyle="--")

    for t in ticks:
        ax.axvline(t, color="gray", linestyle=":", linewidth=1.0)
    ax.axhline(0.0, color="black", linewidth=0.7, alpha=0.5)

    ax.set_xticks(ticks)
    ax.set_xticklabels(["Gamma", "M", "K", "Gamma"], fontsize=11)
    ax.set_ylabel("Energy (eV)")
    ax.set_title("Graphene Energy Bands: Pristine vs Sublattice Symmetry Breaking")
    ax.legend(loc="upper right")
    ax.grid(True, axis="y", alpha=0.3)

    fig.tight_layout()
    fig.savefig("figures/graphene_band_path.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


def plot_chain_comparison(k_vals, cm_eq, cp_eq, cm_dim, cp_dim):
    os.makedirs("figures", exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.3), sharey=True)

    axes[0].plot(k_vals / np.pi, cp_eq, color="#1f77b4", linewidth=2.0)
    axes[0].plot(k_vals / np.pi, cm_eq, color="#1f77b4", linewidth=2.0)
    axes[0].axhline(0.0, color="black", linewidth=0.7, alpha=0.5)
    axes[0].set_title("1D Uniform Chain (t1 = t2 = 1.0 eV)")
    axes[0].set_xlabel("k / pi")
    axes[0].set_ylabel("Energy (eV)")
    axes[0].grid(True, alpha=0.3)

    axes[1].plot(k_vals / np.pi, cp_dim, color="#d62728", linewidth=2.0)
    axes[1].plot(k_vals / np.pi, cm_dim, color="#d62728", linewidth=2.0)
    axes[1].axhline(0.0, color="black", linewidth=0.7, alpha=0.5)
    axes[1].axhspan(-0.6, 0.6, color="#d62728", alpha=0.1, label="Band gap = 1.2 eV")
    axes[1].set_title("1D Dimerized Chain (t1 = 1.0, t2 = 1.6 eV)")
    axes[1].set_xlabel("k / pi")
    axes[1].legend(loc="center", fontsize=9)
    axes[1].grid(True, alpha=0.3)

    fig.suptitle("How Unequal Hopping Opens a Band Gap in 1D", fontsize=12)
    fig.tight_layout()
    fig.savefig("figures/chain_1d_gap.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


def make_all_plots(KX, KY, Em_surf, Ep_surf, dist, Em_0, Ep_0, Em_d, Ep_d, ticks, k_vals, cm_eq, cp_eq, cm_dim, cp_dim):
    plot_dirac_cones(KX, KY, Em_surf, Ep_surf)
    plot_band_path(dist, Em_0, Ep_0, Em_d, Ep_d, ticks)
    plot_chain_comparison(k_vals, cm_eq, cp_eq, cm_dim, cp_dim)
