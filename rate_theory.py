"""
Point-defect rate theory model of void swelling in irradiated austenitic stainless steel.

Mean-field (chemical rate theory) treatment in the style of Brailsford & Bullough (1972)
and Mansur (1978/1994):

  Point-defect balance (concentrations as atomic fractions):
    dCv/dt = eps*K0 - R*Cv*Ci - Dv*kv2*(Cv - Cv_e)
    dCi/dt = eps*K0 - R*Cv*Ci - Di*ki2*Ci

  Sink strengths (m^-2):
    kv2 = Zv*rho_d + 4*pi*r*Nc          ki2 = Zi*rho_d + 4*pi*r*Nc
  (Zi > Zv is the dislocation bias that drives net vacancy flow into voids.)

  Void growth (diffusion-limited):
    dr/dt = (1/r) * [ Dv*(Cv - Cv_e(r)) - Di*Ci ]
    Cv_e(r) = Cv_th * exp( (2*gamma/r - P_gas(r)) * Omega / (kB*T) ),  P_gas = n_He*kB*T / (4/3 pi r^3)

  Swelling:  dV/V = (4/3) pi r^3 Nc

Simplifications (deliberate, documented): fixed void number density (no nucleation model),
fixed dislocation density, ideal-gas helium with a fixed number of He atoms per void, single void size (no size
distribution). These are exactly the extensions a cluster-dynamics model would add.
"""
from dataclasses import dataclass, replace
import numpy as np
from scipy.integrate import solve_ivp

KB = 8.617333e-5  # eV/K


@dataclass(frozen=True)
class Material:
    """Parameters representative of solution-annealed 316 stainless steel (FCC Fe-Cr-Ni)."""
    a0: float = 3.59e-10        # lattice parameter, m
    Em_v: float = 1.30          # vacancy migration energy, eV
    Em_i: float = 0.20          # interstitial migration energy, eV
    Ef_v: float = 1.50          # vacancy formation energy, eV
    Sf_v: float = 1.5           # vacancy formation entropy, kB
    nu: float = 1.0e13          # attempt frequency, 1/s
    r_iv: float = 0.65e-9       # recombination radius, m
    rho_d: float = 1.0e14       # network dislocation density, m^-2
    Zv: float = 1.00            # dislocation capture efficiency, vacancies
    Zi: float = 1.15            # dislocation capture efficiency, interstitials (bias)
    gamma: float = 1.0          # void surface energy, J/m^2
    Nc: float = 5.0e20          # void number density, m^-3
    r0: float = 1.5e-9          # initial (embryo) void radius, m
    n_He: float = 0.0           # helium atoms per void (ideal-gas pressure stabilizes embryos)

    @property
    def Omega(self):            # atomic volume, FCC: a^3/4
        return self.a0**3 / 4.0

    def D(self, Em, T):         # D = (a^2/6)... use jump-based D = a^2 * nu * exp(-Em/kT) / 6 * z ; z=12 -> 2 a^2 nu
        # Simplified FCC: D0 = (1/6) z lambda^2 nu with lambda = a/sqrt(2), z = 12  ->  D0 = a^2 * nu
        return self.a0**2 * self.nu * np.exp(-Em / (KB * T))

    def Dv(self, T): return self.D(self.Em_v, T)
    def Di(self, T): return self.D(self.Em_i, T)

    def Cv_thermal(self, T):
        return np.exp(self.Sf_v) * np.exp(-self.Ef_v / (KB * T))

    def Cv_e_void(self, r, T):
        J_TO_EV = 6.241509e18
        P_gas = self.n_He * 1.380649e-23 * T / ((4.0 / 3.0) * np.pi * r**3)  # ideal gas, Pa
        drive = (2.0 * self.gamma / r - P_gas) * self.Omega * J_TO_EV  # eV
        return self.Cv_thermal(T) * np.exp(drive / (KB * T))

    def recomb(self, T):
        return 4.0 * np.pi * self.r_iv * (self.Di(T) + self.Dv(T)) / self.Omega


@dataclass(frozen=True)
class Irradiation:
    T: float                    # temperature, K
    K0: float = 1.0e-6          # NRT displacement rate, dpa/s
    eps: float = 0.3            # fraction of NRT defects that escape the cascade as free defects


# ---------------------------------------------------------------- full transient ODE

def _rhs_full(t, y, m: Material, irr: Irradiation):
    Cv, Ci, r = y
    r = max(r, 3e-10)           # keep a dissolving void from reaching r = 0
    T = irr.T
    Dv, Di = m.Dv(T), m.Di(T)
    G = irr.eps * irr.K0
    R = m.recomb(T)
    kc2 = 4 * np.pi * r * m.Nc
    Cv_th = m.Cv_thermal(T)
    Cv_er = m.Cv_e_void(r, T)
    # vacancy loss to dislocations and voids, each with its own emission term
    loss_v = Dv * (m.Zv * m.rho_d * (Cv - Cv_th) + kc2 * (Cv - Cv_er))
    loss_i = Di * (m.Zi * m.rho_d + kc2) * Ci
    dCv = G - R * Cv * Ci - loss_v
    dCi = G - R * Cv * Ci - loss_i
    dr = (1.0 / r) * (Dv * (Cv - Cv_er) - Di * Ci)
    return [dCv, dCi, dr]


def solve_transient(m: Material, irr: Irradiation, t_end, n_out=400):
    """Integrate the full stiff system (Cv, Ci, r) from an unirradiated start."""
    y0 = [m.Cv_thermal(irr.T), 0.0, m.r0]
    t_eval = np.logspace(-8, np.log10(t_end), n_out)
    sol = solve_ivp(_rhs_full, (0, t_end), y0, args=(m, irr), method="LSODA",
                    t_eval=t_eval, rtol=1e-8, atol=[1e-30, 1e-30, 1e-15])
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol


# ---------------------------------------------------------------- quasi-steady-state

def steady_concentrations(m: Material, irr: Irradiation, r):
    """
    Point defects equilibrate in seconds-to-hours; voids grow over months. So for a given
    void radius, solve the two balance equations at steady state analytically.

    With Gv = G + Dv*(Zv*rho*Cv_th + kc2*Cv_er) (vacancy production + thermal emission),
    av = Dv*kv2, ai = Di*ki2, E = Gv - G:
        Ci = (av*Cv - E)/ai
        (R*av/ai) Cv^2 + (av - R*E/ai) Cv - (G + E) = 0
    """
    T = irr.T
    Dv, Di = m.Dv(T), m.Di(T)
    G = irr.eps * irr.K0
    R = m.recomb(T)
    kc2 = 4 * np.pi * r * m.Nc
    av = Dv * (m.Zv * m.rho_d + kc2)
    ai = Di * (m.Zi * m.rho_d + kc2)
    E = Dv * (m.Zv * m.rho_d * m.Cv_thermal(T) + kc2 * m.Cv_e_void(r, T))
    A = R * av / ai
    B = av - R * E / ai
    C = -(G + E)
    disc = B * B - 4 * A * C
    # numerically stable positive root
    Cv = (2 * -C) / (B + np.sqrt(disc)) if B > 0 else (-B + np.sqrt(disc)) / (2 * A)
    Ci = (av * Cv - E) / ai
    return Cv, Ci


def void_growth_rate(m: Material, irr: Irradiation, r):
    Cv, Ci = steady_concentrations(m, irr, r)
    T = irr.T
    return (1.0 / r) * (m.Dv(T) * (Cv - m.Cv_e_void(r, T)) - m.Di(T) * Ci)


def swelling_vs_dose(m: Material, irr: Irradiation, dpa_max, n_out=200):
    """Integrate void radius with QSS defect concentrations. Returns (dpa, r, swelling %)."""
    t_end = dpa_max / irr.K0

    def rhs(t, y):
        r = max(y[0], 2e-10)
        return [void_growth_rate(m, irr, r)]

    def collapsed(t, y):   # void shrinks back below an embryo size -> stop
        return y[0] - 3e-10
    collapsed.terminal = True

    t_eval = np.linspace(0, t_end, n_out)
    sol = solve_ivp(rhs, (0, t_end), [m.r0], method="LSODA", t_eval=t_eval,
                    rtol=1e-7, atol=1e-14, events=collapsed)
    r = np.full_like(t_eval, 0.0)
    r[: len(sol.y[0])] = sol.y[0]
    if len(sol.y[0]) < len(t_eval):
        r[len(sol.y[0]):] = 0.0      # void annealed out
    swell = 100 * (4 / 3) * np.pi * r**3 * m.Nc
    return t_eval * irr.K0, r, swell


def swelling_at_dose(m, irr, dpa):
    return swelling_vs_dose(m, irr, dpa, n_out=2)[2][-1]


def with_(m: Material, **kw):
    return replace(m, **kw)
