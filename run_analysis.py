"""Generate all figures for the void-swelling rate-theory model"""
import os
import numpy as np
import matplotlib.pyplot as plt
from rate_theory import (Material, Irradiation, solve_transient, steady_concentrations,
                         void_growth_rate, swelling_vs_dose, with_)

OUT = "figures"
os.makedirs(OUT, exist_ok=True)

# ---- style: recessive axes/grid, thin marks, validated categorical + sequential palette
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
SEQ = ["#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]   # blue ramp
TEXT, TEXT2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 200, "font.size": 10,
    "font.family": "DejaVu Sans", "axes.edgecolor": "#bdbdbd", "axes.linewidth": 0.8,
    "axes.labelcolor": TEXT, "xtick.color": TEXT2, "ytick.color": TEXT2,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False,
    "lines.linewidth": 2.0, "legend.frameon": False, "axes.titlesize": 11,
    "axes.titleweight": "bold", "axes.titlelocation": "left",
})
C2K = 273.15
m = Material()


def swelling_rate(mat, irr, r=10e-9):
    """Instantaneous swelling rate (%/dpa) for voids of radius r."""
    return 100 * 4 * np.pi * r**2 * mat.Nc * void_growth_rate(mat, irr, r) / irr.K0


def save(fig, name):
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, name), bbox_inches="tight")
    plt.close(fig)
    print("wrote", name)


# ---------------------------------------------------------------- 1. defect buildup
def fig_transient():
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    T = 400 + C2K
    m_low = with_(m, rho_d=1e12, Nc=1e18)   # low sink density makes the recombination regime visible
    irr = Irradiation(T=T, K0=1e-6)
    sol = solve_transient(m_low, irr, t_end=1e7)
    ax.loglog(sol.t, sol.y[0], color=BLUE, label="Vacancies $C_v$")
    ax.loglog(sol.t, sol.y[1], color=ORANGE, label="Interstitials $C_i$")
    Cv_ss, Ci_ss = steady_concentrations(m_low, irr, sol.y[2, -1])
    ax.axhline(Cv_ss, color=BLUE, lw=1, ls=":", alpha=0.8)
    ax.axhline(Ci_ss, color=ORANGE, lw=1, ls=":", alpha=0.8)
    ax.text(sol.t[-1], Cv_ss * 1.6, "analytic steady state", ha="right", va="bottom",
            fontsize=8, color=TEXT2)
    # regime annotations
    for x, lab in [(1e-6, "buildup\n$C \\propto Kt$"), (3e-1, "recombination\ndominated"),
                   (2e5, "sink\ndominated")]:
        ax.text(x, 1e-15, lab, ha="center", fontsize=8, color=TEXT2)
    ax.set_ylim(1e-16, 1e-4)
    ax.set_xlim(1e-8, 1e7)
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Concentration (atomic fraction)")
    ax.set_title("Point-defect buildup, 400 °C, 10$^{-6}$ dpa/s (low sink density)")
    ax.legend(loc="upper left")
    save(fig, "1_defect_buildup.png")


# ---------------------------------------------------------------- 2. bell curve + dose-rate shift
def fig_bell():
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    Ts = np.linspace(250, 850, 241)
    cases = [(1e-7, "10$^{-7}$ dpa/s (thermal reactor)", BLUE),
             (1e-6, "10$^{-6}$ dpa/s (fast reactor)", ORANGE),
             (1e-3, "10$^{-3}$ dpa/s (ion beam)", AQUA)]
    for K0, lab, c in cases:
        rate = np.array([swelling_rate(m, Irradiation(T=t + C2K, K0=K0)) for t in Ts])
        rate = np.where(rate > 0, rate, np.nan)
        ax.plot(Ts, rate, color=c, label=lab)
        i = np.nanargmax(rate)
        ax.plot(Ts[i], rate[i], "o", ms=6, color=c, mec="white", mew=1.5)
        ax.annotate(f"{Ts[i]:.0f} °C", (Ts[i], rate[i]), xytext=(0, 7),
                    textcoords="offset points", ha="center", fontsize=8, color=TEXT)
    ax.set_xlabel("Irradiation temperature (°C)")
    ax.set_ylabel("Swelling rate (% per dpa)")
    ax.set_title("Swelling max at intermediate T, shifts with dose rate")
    ax.set_ylim(0, None)
    ax.legend(loc="upper right", fontsize=8.5)
    save(fig, "2_swelling_rate_vs_T.png")


# ---------------------------------------------------------------- 3. swelling vs dose
def fig_dose():
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    temps = [350, 400, 450, 500, 550, 600]
    for t, c in zip(temps, SEQ):
        dpa, r, sw = swelling_vs_dose(m, Irradiation(T=t + C2K), 40, n_out=200)
        ax.plot(dpa, sw, color=c)
        ax.text(dpa[-1] + 0.6, sw[-1], f"{t} °C", va="center", fontsize=8, color=TEXT)
    ax.set_xlim(0, 46)
    ax.set_ylim(0, None)
    ax.set_xlabel("Dose (dpa)")
    ax.set_ylabel("Void swelling ΔV/V (%)")
    ax.set_title("Swelling vs dose, 10$^{-6}$ dpa/s")
    ax.text(1, 28, "600 °C: embryos are smaller than the\ncritical radius and dissolve, so no swelling",
            fontsize=8, color=TEXT2, ha="left", va="top")
    save(fig, "3_swelling_vs_dose.png")


# ---------------------------------------------------------------- 4. critical radius
def critical_radius(mat, irr):
    rs = np.logspace(np.log10(3e-10), np.log10(2e-7), 400)
    g = np.array([void_growth_rate(mat, irr, r) for r in rs])
    if np.all(g > 0):
        return np.nan            
    if np.all(g < 0):
        return np.nan
    j = np.where(np.diff(np.sign(g)) > 0)[0]
    if len(j) == 0:
        return np.nan
    j = j[0]
    return rs[j] - g[j] * (rs[j + 1] - rs[j]) / (g[j + 1] - g[j])


def fig_rcrit():
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    Ts = np.linspace(450, 750, 121)
    for K0, lab, c in [(1e-6, "10$^{-6}$ dpa/s", ORANGE), (1e-3, "10$^{-3}$ dpa/s", AQUA)]:
        rc = np.array([critical_radius(m, Irradiation(T=t + C2K, K0=K0)) for t in Ts])
        ax.semilogy(Ts, rc * 1e9, color=c, label=lab)
        # T_crit: where the critical radius crosses the embryo radius
        ok = np.isfinite(rc)
        j = np.where(np.diff(np.sign(rc[ok] - m.r0)) > 0)[0]
        if len(j):
            T_ok, rc_ok = Ts[ok], rc[ok]
            k = j[0]
            T_crit = T_ok[k] + (m.r0 - rc_ok[k]) * (T_ok[k + 1] - T_ok[k]) / (rc_ok[k + 1] - rc_ok[k])
            ax.plot([T_crit, T_crit], [1e-3, m.r0 * 1e9], color="#4d4d4d", lw=1.2, ls="--")
            ax.text(T_crit + 3, m.r0 * 1e9 * 0.9, "$T_{crit}$", fontsize=9, color=TEXT, va="top")
    ax.axhline(m.r0 * 1e9, color=TEXT2, lw=1, ls="--")
    ax.text(455, m.r0 * 1e9 * 1.15, f"embryo radius in model ({m.r0*1e9:.1f} nm)",
            fontsize=8, color=TEXT2)
    ax.set_ylim(0.25, None)
    ax.set_xlabel("Irradiation temperature (°C)")
    ax.set_ylabel("Critical void radius (nm)")
    ax.set_title("Critical T separates void growth and dissolution regions")
    ax.legend(loc="upper left")
    save(fig, "4_critical_radius.png")


# ---------------------------------------------------------------- 5. sink balance
def fig_sinks():
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    rhos = np.logspace(12, 16, 161)
    r = 10e-9
    void_sink = 4 * np.pi * r * m.Nc
    for t, c in [(450, BLUE), (550, ORANGE)]:
        rate = [swelling_rate(with_(m, rho_d=rho), Irradiation(T=t + C2K), r) for rho in rhos]
        ax.semilogx(rhos / void_sink, rate, color=c, label=f"{t} °C")
    ax.axvline(1.0, color=TEXT2, lw=1, ls="--")
    ax.text(0.9, 0.02, "dislocation sink\n= void sink", fontsize=8, color=TEXT2, ha="right")
    ax.set_xlabel("Sink-strength ratio  Q = ρ$_d$ / (4π r N$_c$)")
    ax.set_ylabel("Swelling rate (% per dpa)")
    ax.set_title("Swelling peaks when dislocation and void sinks are comparable")
    ax.legend(loc="upper right")
    save(fig, "5_sink_balance.png")


# ---------------------------------------------------------------- validation
def check_qss():
    """QSS defect concentrations vs full transient ODE at long times."""
    rows = []
    for t in [400, 450, 500, 550]:
        irr = Irradiation(T=t + C2K)
        sol = solve_transient(m, irr, t_end=1e5)
        cv, ci = steady_concentrations(m, irr, sol.y[2, -1])
        rows.append((t, sol.y[0, -1], cv, sol.y[1, -1], ci))
    print("\nQSS check (full ODE vs analytic steady state at t = 1e5 s)")
    print(f"{'T (C)':>6} {'Cv ODE':>11} {'Cv QSS':>11} {'Ci ODE':>11} {'Ci QSS':>11}")
    for r in rows:
        print(f"{r[0]:>6} {r[1]:>11.3e} {r[2]:>11.3e} {r[3]:>11.3e} {r[4]:>11.3e}")


if __name__ == "__main__":
    fig_transient()
    fig_bell()
    fig_dose()
    fig_rcrit()
    fig_sinks()
    check_qss()
