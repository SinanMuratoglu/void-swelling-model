# Void Swelling in Irradiated 316 Stainless Steel: A Point-Defect Rate-Theory Model

A mean-field rate-theory model of void swelling, one of the main processes that limits the life of core structural materials in fast reactors. Neutron damage creates vacancies and self-interstitials. Dislocations absorb interstitials more readily than vacancies which creates a net flux of vacancies flowing into voids, and the metal swells.

## Model

**Point-defect balance** (concentrations in atomic fraction):

    dCv/dt = εK₀ − R·Cv·Ci − Dv·Zv·ρd·(Cv − Cv_th) − Dv·4πrNc·(Cv − Cv_e(r))
    dCi/dt = εK₀ − R·Cv·Ci − Di·(Zi·ρd + 4πrNc)·Ci

| Term | Meaning |
|---|---|
| εK₀ | free-defect production (NRT dose rate * fraction surviving the cascade) |
| R = 4π r_iv (Di + Dv)/Ω | vacancy–interstitial recombination |
| Zi > Zv | dislocation bias |
| Cv_th = e^(Sf/k) e^(−Ef/kT) | thermal vacancy concentration |
| Cv_e(r) = Cv_th · exp[(2γ/r − P_gas)Ω/kT] | vacancy concentration in equilibrium with a void of radius r |

**Void growth and swelling**

    dr/dt = (1/r)·[Dv·(Cv − Cv_e(r)) − Di·Ci]
    ΔV/V = (4/3)π r³ Nc

**Numerics** 

The full stiff system (Cv, Ci, r) is integrated with LSODA. For long dose histories, the model takes advantage of the large gap in timescales: point defects reach steady state in hours or less, while voids only grow appreciably at month timescales. So the steady-state balance is solved analytically and only r(t) is integrated. At 400–550 °C the two methods agree to 4 sigfigs (`run_analysis.py → check_qss`).

## Parameters (~ solution-annealed 316 SS)

E_m^v = 1.30 eV, E_m^i = 0.20 eV, E_f^v = 1.50 eV, S_f^v = 1.5 k, a₀ = 0.359 nm, ρd = 10¹⁴ m⁻², Zi/Zv = 1.15, γ = 1 J/m², Nc = 5×10²⁰ m⁻³, r_iv = 0.65 nm, ε = 0.3. All of them live in one `Material` dataclass, so any of them can be swept.

## Results

1. **Defect buildup** (`1_defect_buildup.png`): the classic sequence of linear buildup, then a recombination-dominated stage where Ci ∝ t^(−1/2), then a sink-dominated steady state. Transient solution lands on analytical steady state.
2. **Swelling vs. temperature** (`2_swelling_rate_vs_T.png`): bell-shaped. At low T, vacancies move slowly and mostly recombine. At high T, voids thermally emit vacancies faster than the bias delivers them. The peak sits near 560 °C at 10⁻⁶ dpa/s and moves about 170 °C higher at ion-beam dose rates.
3. **Swelling vs. dose** (`3_swelling_vs_dose.png`): growth at roughly steady rates of a few tenths of a percent per dpa at the peak temperature.
4. **Critical radius** (`4_critical_radius.png`): at a given temperature, voids smaller than r_c dissolve and larger ones grow. r_c rises steeply with temperature, which explains the sharp high-temperature cutoff: once r_c is larger than the embryo size, voids don't proliferate.
5. **Sink balance** (`5_sink_balance.png`): swelling is fastest when dislocation and void sink strengths are comparable (Q ≈ 1–3). This is why cold work and dense precipitate/sink microstructures are used to make swelling-resistant alloys.

## Limitations and next steps

- **No nucleation.** The model uses a fixed void density and embryo size, so it has no incubation dose. Real 316 swells little for the first 10–40 dpa, then settles at about 1 %/dpa. The natural next step is probably cluster dynamics: evolving the whole vacancy-cluster size distribution, so that nucleation, incubation, and the gradual high-temperature decline arise from the model instead of being put in by hand.
- Helium is supported as an ideal gas with a fixed number of He atoms per void. A real-gas equation of state and helium production from (n,α) reactions would make it realistic.
- The dislocation density is fixed. In reality, irradiation drives it toward about 10¹⁴–10¹⁵ m⁻² regardless of where it starts.
- Parameters are representative of literature rather than being fit to data;calibrating against published EBR-II/FFTF swelling data would be a good validation.

## Run

    pip install -r requirements.txt
    python run_analysis.py      # writes figures/ and prints the QSS validation table

References: Brailsford & Bullough, *J. Nucl. Mater.* 44 (1972); Mansur, *J. Nucl. Mater.* 216 (1994); G.S. Was, *Fundamentals of Radiation Materials Science*, ch. 7–8.
