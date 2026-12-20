import math
import os
import numpy as np


t_hop = 2.7
a_lat = 2.46
a_cc = a_lat / math.sqrt(3.0)


def graphene_off_diag(kx, ky):
    d1 = [0.0, a_cc]
    d2 = [0.5 * a_lat, -0.5 * a_cc]
    d3 = [-0.5 * a_lat, -0.5 * a_cc]
    f = 0.0 + 0.0j
    for d in [d1, d2, d3]:
        phase = kx * d[0] + ky * d[1]
        f = f - t_hop * np.exp(1j * phase)
    return f


def graphene_energies(kx, ky, delta=0.0):
    f = graphene_off_diag(kx, ky)
    H = np.array([[delta, f], [np.conj(f), -delta]], dtype=complex)
    vals = np.linalg.eigvalsh(H)
    return float(vals[0]), float(vals[1])


def sample_surface(n_grid=121):
    k_lim = 2.0 * math.pi / a_lat
    kx_vals = np.linspace(-k_lim, k_lim, n_grid)
    ky_vals = np.linspace(-k_lim, k_lim, n_grid)
    KX, KY = np.meshgrid(kx_vals, ky_vals)
    E_minus = np.zeros_like(KX)
    E_plus = np.zeros_like(KX)

    for i in range(n_grid):
        for j in range(n_grid):
            em, ep = graphene_energies(KX[i, j], KY[i, j], 0.0)
            E_minus[i, j] = em
            E_plus[i, j] = ep

    return KX, KY, E_minus, E_plus


def sample_high_symmetry_path(delta=0.0, n_seg=80):
    gamma = np.array([0.0, 0.0])
    m_pt = np.array([math.pi / a_lat, math.pi / (math.sqrt(3.0) * a_lat)])
    k_pt = np.array([4.0 * math.pi / (3.0 * a_lat), 0.0])

    segments = [(gamma, m_pt), (m_pt, k_pt), (k_pt, gamma)]
    dist = []
    e_minus = []
    e_plus = []
    ticks = [0.0]
    total_d = 0.0

    for start, end in segments:
        seg_len = float(np.linalg.norm(end - start))
        for s in range(n_seg):
            frac = s / float(n_seg)
            k = start + frac * (end - start)
            em, ep = graphene_energies(k[0], k[1], delta)
            dist.append(total_d + frac * seg_len)
            e_minus.append(em)
            e_plus.append(ep)
        total_d = total_d + seg_len
        ticks.append(total_d)

    em, ep = graphene_energies(gamma[0], gamma[1], delta)
    dist.append(total_d)
    e_minus.append(em)
    e_plus.append(ep)

    return np.array(dist), np.array(e_minus), np.array(e_plus), ticks


def chain_1d_bands(t1, t2, n_k=201):
    k_vals = np.linspace(-math.pi, math.pi, n_k)
    e_minus = np.zeros(n_k)
    e_plus = np.zeros(n_k)

    for i in range(n_k):
        k = k_vals[i]
        f = -t1 - t2 * np.exp(-1j * k)
        H = np.array([[0.0, f], [np.conj(f), 0.0]], dtype=complex)
        vals = np.linalg.eigvalsh(H)
        e_minus[i] = vals[0]
        e_plus[i] = vals[1]

    return k_vals, e_minus, e_plus


def save_summary(gap_pristine, gap_gapped, gap_metal, gap_dimer):
    os.makedirs("results", exist_ok=True)
    with open("results/band_summary.csv", "w") as f:
        f.write("model,hopping_t_eV,parameter,min_band_gap_eV\n")
        f.write(f"pristine_graphene,{t_hop:.2f},delta=0.0,{gap_pristine:.6f}\n")
        f.write(f"gapped_graphene,{t_hop:.2f},delta=0.5,{gap_gapped:.6f}\n")
        f.write(f"1d_uniform_chain,1.00,t1=t2=1.0,{gap_metal:.6f}\n")
        f.write(f"1d_dimerized_chain,1.00,t1=1.0 t2=1.6,{gap_dimer:.6f}\n")


def check_physics():
    em_g, ep_g = graphene_energies(0.0, 0.0, 0.0)
    em_k, ep_k = graphene_energies(4.0 * math.pi / (3.0 * a_lat), 0.0, 0.0)
    em_m, ep_m = graphene_energies(math.pi / a_lat, math.pi / (math.sqrt(3.0) * a_lat), 0.0)
    em_kg, ep_kg = graphene_energies(4.0 * math.pi / (3.0 * a_lat), 0.0, 0.5)

    _, c_em, c_ep = chain_1d_bands(1.0, 1.6, 401)
    dimer_gap = float(np.min(c_ep - c_em))

    assert abs(ep_g - 3.0 * t_hop) < 1e-9
    assert abs(em_g + 3.0 * t_hop) < 1e-9
    assert abs(ep_k - em_k) < 1e-9
    assert abs(ep_m - t_hop) < 1e-9
    assert abs(em_m + t_hop) < 1e-9
    assert abs((ep_kg - em_kg) - 1.0) < 1e-9
    assert abs(dimer_gap - 1.2) < 1e-5

    print(
        f"check passed: E(Gamma)=+-{ep_g:.2f} eV, gap(K)={ep_k - em_k:.2e} eV, "
        f"E(M)=+-{ep_m:.2f} eV, gapped_graphene_gap={ep_kg - em_kg:.2f} eV, "
        f"1d_dimer_gap={dimer_gap:.3f} eV"
    )


def main():
    from plots import make_all_plots

    check_physics()

    KX, KY, Em_surf, Ep_surf = sample_surface(121)
    dist, Em_0, Ep_0, ticks = sample_high_symmetry_path(0.0, 80)
    _, Em_d, Ep_d, _ = sample_high_symmetry_path(0.5, 80)
    k_vals, cm_eq, cp_eq = chain_1d_bands(1.0, 1.0, 201)
    _, cm_dim, cp_dim = chain_1d_bands(1.0, 1.6, 201)

    gap_pristine = float(np.min(Ep_0 - Em_0))
    gap_gapped = float(np.min(Ep_d - Em_d))
    gap_metal = float(np.min(cp_eq - cm_eq))
    gap_dimer = float(np.min(cp_dim - cm_dim))

    save_summary(gap_pristine, gap_gapped, gap_metal, gap_dimer)
    make_all_plots(KX, KY, Em_surf, Ep_surf, dist, Em_0, Ep_0, Em_d, Ep_d, ticks, k_vals, cm_eq, cp_eq, cm_dim, cp_dim)

    print(f"pristine gap = {gap_pristine:.2e} eV | gapped (delta=0.5) gap = {gap_gapped:.3f} eV")
    print(f"1D uniform gap = {gap_metal:.2e} eV | 1D dimerized gap = {gap_dimer:.3f} eV")


if __name__ == "__main__":
    main()
