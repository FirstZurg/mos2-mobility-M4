"""
mobility_2d_final.py

Companion code for the manuscript
"Thickness Scaling of Electron Mobility in MoS2 Transistor Channels:
Planar Alignment, Dielectric Screening, and Remote Phonon Scattering"
(E. A. Tarasenko).

Running this single script reproduces every quantitative result of the
paper: Table 1 (MoS2 vs ultrathin Si), Table 2 (monolayer on different
dielectrics), the crossover thickness t_cross, the impurity-free phonon
ceiling of the monolayer, and Figure 1 (fig_mos2_2d_M4.png).

Usage: python mobility_2d_final.py
"""

import numpy as np
import matplotlib.pyplot as plt

# --- Physical constants (SI) ---
K_B = 1.380649e-23           # Boltzmann constant, J/K
E_CHARGE = 1.602176634e-19   # elementary charge, C

# --- Model parameters ---
T_0 = 1.15       # interlayer correlation length, nm
MU_AC0 = 1150.0  # acoustic-phonon prefactor (single calibrated constant), cm^2/(V s)
MU_OP0 = 135.0   # intrinsic optical-phonon prefactor, cm^2/(V s)
HW_OP = 0.048    # intrinsic optical-phonon energy, eV
MU_IMP0 = 380.0  # charged-impurity prefactor, cm^2/(V s)
EPS_REF = 2.45   # reference screening (SiO2)

# Substrate database:
# (hbar*omega_SO [eV], SO coupling g_SO, permittivity eps_sub, N_imp [1e11 cm^-2])
SUBSTRATES = {
    "suspended": (0.050, 0.000, 1.0, 0.15),
    "hBN":       (0.101, 0.015, 4.0, 1.20),
    "SiO2":      (0.060, 0.045, 3.9, 6.00),
    "HfO2":      (0.021, 0.038, 22.0, 6.00),
}


def planar_pinning_factor(t_nm, t_0=T_0):
    """Planar-alignment parameter eta_2D(t_ch) = exp[-(t_ch/t_0)^2]."""
    nz2 = 1.0 / 3.0 + (2.0 / 3.0) * np.exp(-((t_nm / t_0) ** 2))
    return float(np.clip(1.5 * (nz2 - 1.0 / 3.0), 0.0, 1.0))


def mobility_mos2_final(T, t_nm, substrate="suspended"):
    """Total drift mobility of MoS2 (cm^2/(V s)) via Matthiessen's rule."""
    eta = planar_pinning_factor(t_nm)
    kT = K_B * T / E_CHARGE  # eV

    # 1) Longitudinal acoustic phonons
    mu_ac = MU_AC0 * (300.0 / T)

    # 2) Intrinsic optical phonons; interlayer modes suppressed by planar alignment
    n_op = 1.0 / (np.exp(HW_OP / kT) - 1.0)
    mu_op = (MU_OP0 / max(n_op, 1e-9)) / (1.0 - 0.55 * eta)

    # 3) Substrate SO phonons and 4) charged-impurity screening
    hw_so, g_so, eps_sub, n_imp = SUBSTRATES[substrate]
    eps_env = 0.5 * (1.0 + eps_sub)
    mu_imp = (MU_IMP0 / n_imp) * ((eps_env / EPS_REF) ** 2)
    if g_so > 0.0:
        n_so = 1.0 / (np.exp(hw_so / kT) - 1.0)
        mu_so = 1.0 / (g_so * n_so * (0.4 + 0.6 * eta))
    else:
        mu_so = np.inf

    mu_tot = 1.0 / (1.0 / mu_ac + 1.0 / mu_op + 1.0 / mu_so + 1.0 / mu_imp)
    return {"eta": eta, "mu_ac": mu_ac, "mu_op": mu_op,
            "mu_so": mu_so, "mu_imp": mu_imp, "mu_tot": mu_tot}


def mobility_silicon_scaled(t_nm, T=300.0):
    """Ultrathin-body Si mobility: mu_bulk / [1 + (3.2 nm / t)^6]."""
    mu_bulk = 1400.0 * ((300.0 / T) ** 2.4)
    return mu_bulk / (1.0 + (3.2 / max(t_nm, 0.3)) ** 6)


def crossover_thickness():
    """Thickness where mu_MoS2 (suspended) equals mu_Si."""
    f = lambda t: mobility_mos2_final(300.0, t, "suspended")["mu_tot"] \
                  - mobility_silicon_scaled(t)
    lo, hi = 0.3, 5.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(lo) * f(mid) <= 0.0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def make_figure():
    plt.rcParams.update({"font.size": 13, "figure.dpi": 300})
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.5, 4.2))

    t_grid = np.linspace(0.5, 5.0, 300)
    mu_si = [mobility_silicon_scaled(t) for t in t_grid]
    mu_susp = [mobility_mos2_final(300.0, t, "suspended")["mu_tot"] for t in t_grid]
    mu_hbn = [mobility_mos2_final(300.0, t, "hBN")["mu_tot"] for t in t_grid]
    t_cr = crossover_thickness()

    ax1.semilogy(t_grid, mu_si, "--", color="#7f7f7f", lw=2.2,
                 label=r"Si ($\propto t_{\mathrm{ch}}^{6}$)")
    ax1.semilogy(t_grid, mu_susp, "-", color="#2b7bba", lw=2.4,
                 label=r"MoS$_2$ (suspended)")
    ax1.semilogy(t_grid, mu_hbn, "-", color="#2ca02c", lw=2.0,
                 label=r"MoS$_2$ / h-BN")
    ax1.axvline(0.65, color="#d62728", ls=":", lw=1.4,
                label="Monolayer 1L (0.65 nm)")
    ax1.axvline(t_cr, color="#9467bd", ls="-.", lw=1.4,
                label="Crossover (%.2f nm)" % t_cr)
    ax1.set_xlabel(r"Channel thickness $t_{\mathrm{ch}}$ (nm)")
    ax1.set_ylabel(r"Mobility $\mu$ (cm$^2$/(V$\cdot$s))")
    ax1.set_title(r"(a) Sub-1-nm scaling: MoS$_2$ vs Si")
    ax1.set_ylim(0.05, 5000)
    ax1.grid(True, which="both", ls=":", alpha=0.5)
    ax1.legend(loc="lower right", fontsize=10)

    T_grid = np.linspace(100, 450, 120)
    for key, lbl, col in [("suspended", "Suspended", "#2b7bba"),
                          ("hBN", "h-BN", "#2ca02c"),
                          ("SiO2", r"SiO$_2$", "#ff7f0e"),
                          ("HfO2", r"HfO$_2$", "#d62728")]:
        mu_T = [mobility_mos2_final(T, 0.65, key)["mu_tot"] for T in T_grid]
        ax2.loglog(T_grid, mu_T, lw=2.2, color=col, label=lbl)
    ax2.set_xlabel(r"Temperature $T$ (K)")
    ax2.set_ylabel(r"Mobility $\mu$ (cm$^2$/(V$\cdot$s))")
    ax2.set_title("(b) Monolayer on different dielectrics")
    ax2.grid(True, which="both", ls=":", alpha=0.5)
    ax2.legend(loc="lower right", fontsize=10)

    eta_arr = [planar_pinning_factor(t) for t in t_grid]
    ax3.plot(t_grid, eta_arr, color="#9467bd", lw=2.4)
    ax3.scatter([0.65], [planar_pinning_factor(0.65)], color="#d62728",
                zorder=5, label=r"1L ($\eta_{2D}=0.727$)")
    ax3.set_xlabel(r"Channel thickness $t_{\mathrm{ch}}$ (nm)")
    ax3.set_ylabel(r"Planar alignment $\eta_{2D}$")
    ax3.set_title("(c) Planar alignment of the carrier")
    ax3.set_ylim(0, 1.05)
    ax3.grid(True, ls=":", alpha=0.5)
    ax3.legend(loc="upper right", fontsize=11)

    plt.tight_layout()
    plt.savefig("fig_mos2_2d_M4.png", dpi=300)
    plt.close()


def main():
    print("=== TABLE 1: MoS2 (suspended) vs ultrathin Si, T = 300 K ===")
    for t in [5.0, 2.6, 1.95, 1.30, 0.65]:
        r = mobility_mos2_final(300.0, t, "suspended")
        ms = mobility_silicon_scaled(t)
        print(f"t = {t:4.2f} nm | eta = {r['eta']:.3f} | "
              f"mu_Si = {ms:8.2f} | mu_MoS2 = {r['mu_tot']:6.1f} | "
              f"ratio = {r['mu_tot']/ms:9.2f}x")

    print()
    print("=== TABLE 2: monolayer (0.65 nm) on different dielectrics, T = 300 K ===")
    for key, name in [("suspended", "suspended"), ("hBN", "hBN"),
                      ("SiO2", "SiO2"), ("HfO2", "HfO2")]:
        r = mobility_mos2_final(300.0, 0.65, key)
        so = "    inf" if not np.isfinite(r["mu_so"]) else f"{r['mu_so']:7.1f}"
        print(f"{name:<10} | mu_SO = {so:>8} | mu_imp = {r['mu_imp']:7.1f} | "
              f"mu_M4 = {r['mu_tot']:.1f}")

    t_cr = crossover_thickness()
    r0 = mobility_mos2_final(300.0, 0.65)
    ceiling = 1.0 / (1.0 / r0["mu_ac"] + 1.0 / r0["mu_op"])
    print()
    print(f"Crossover: t_cross = {t_cr:.2f} nm")
    print(f"Impurity-free phonon limit of the monolayer: {ceiling:.0f} cm^2/(V s)")
    make_figure()
    print("Figure saved: fig_mos2_2d_M4.png")


if __name__ == "__main__":
    main()
