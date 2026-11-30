# Void Swelling in Irradiated 316 Stainless Steel: A Point-Defect Rate-Theory Model

A mean-field rate-theory model of void swelling, one of the main processes that limits the life of core structural materials in fast reactors. Neutron damage creates vacancies and self-interstitials. Dislocations absorb interstitials a little more readily than vacancies (the dislocation bias), so a net flux of vacancies flows into voids and the metal swells.

## Model

**Point-defect balance** (concentrations in atomic fraction):

    dCv/dt = εK₀ − R·Cv·Ci − Dv·Zv·ρd·(Cv − Cv_th) − Dv·4πrNc·(Cv − Cv_e(r))
    dCi/dt = εK₀ − R·Cv·Ci − Di·(Zi·ρd + 4πrNc)·Ci

| Term | Meaning |
|---|---|
| εK₀ | free-defect production (NRT dose rate × fraction surviving the cascade) |
| R = 4π r_iv (Di + Dv)/Ω | vacancy–interstitial recombination |
| Zi > Zv | dislocation bias: the driving force for swelling |
| Cv_th = e^(Sf/k) e^(−Ef/kT) | thermal vacancy concentration |
| Cv_e(r) = Cv_th · exp[(2γ/r − P_gas)Ω/kT] | vacancy concentration in equilibrium with a void of radius r (Gibbs–Thomson) |

**Void growth and swelling**

    dr/dt = (1/r)·[Dv·(Cv − Cv_e(r)) − Di·Ci]
    ΔV/V = (4/3)π r³ Nc

**Numerics.** The full stiff system (Cv, Ci, r) is integrated with LSODA. For long dose histories, the model takes advantage of the large gap in timescales: point defects reach steady state in hours or less, while voids grow over months. So the steady-state balance is solved analytically (it reduces to a quadratic in Cv) and only r(t) is integrated. At 400–550 °C the two methods agree to 4 significant figures (`run_analysis.py → check_qss`).

## Parameters (representative of solution-annealed 316 SS)

E_m^v = 1.30 eV, E_m^i = 0.20 eV, E_f^v = 1.50 eV, S_f^v = 1.5 k, a₀ = 0.359 nm, ρd = 10¹⁴ m⁻², Zi/Zv = 1.15, γ = 1 J/m², Nc = 5×10²⁰ m⁻³, r_iv = 0.65 nm, ε = 0.3. All of them live in one `Material` dataclass, so any of them can be swept.

## Results

1. **Defect buildup** (`1_defect_buildup.png`): the classic sequence of linear buildup, then a recombination-dominated stage where Ci ∝ t^(−1/2), then a sink-dominated steady state. The transient solution lands on the analytic steady state.
2. **Swelling vs. temperature** (`2_swelling_rate_vs_T.png`): a bell-shaped curve. At low T, vacancies move slowly and mostly recombine. At high T, voids thermally emit vacancies faster than the bias delivers them. The peak sits near 560 °C at 10⁻⁶ dpa/s and **moves about 170 °C higher at ion-beam dose rates**. That shift is why ion-irradiation experiments are run hotter than the reactor conditions they emulate.
3. **Swelling vs. dose** (`3_swelling_vs_dose.png`): growth at roughly steady rates of a few tenths of a percent per dpa at the peak temperature.
4. **Critical radius** (`4_critical_radius.png`): at a given temperature, voids smaller than r_c dissolve and larger ones grow. r_c rises steeply with temperature, which explains the sharp high-temperature cutoff: once r_c is larger than the embryo size, voids never get started.
5. **Sink balance** (`5_sink_balance.png`): swelling is fastest when dislocation and void sink strengths are comparable (Q ≈ 1–3). This is the reason cold work and dense precipitate/sink microstructures are used to make swelling-resistant alloys.

## Limitations and next steps

- **No nucleation.** The model uses a fixed void density and embryo size, so it has no incubation dose. Real 316 swells little for the first 10–40 dpa, then settles at about 1 %/dpa. The natural next step is **cluster dynamics**: evolving the whole vacancy-cluster size distribution, so that nucleation, incubation, and the gradual high-temperature decline come out of the model instead of being put in by hand.
- Helium is supported as an ideal gas with a fixed number of He atoms per void. A real-gas equation of state and helium production from (n,α) reactions would make it realistic.
- The dislocation density is fixed. In reality, irradiation drives it toward about 10¹⁴–10¹⁵ m⁻² regardless of where it starts.
- Parameters are literature-representative, not fitted to data. Calibrating against published EBR-II/FFTF swelling data is a good validation exercise.

## Run

    pip install -r requirements.txt
    python run_analysis.py      # writes figures/ and prints the QSS validation table

References: Brailsford & Bullough, *J. Nucl. Mater.* 44 (1972); Mansur, *J. Nucl. Mater.* 216 (1994); G.S. Was, *Fundamentals of Radiation Materials Science*, ch. 7–8.
