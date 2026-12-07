# Hydrocortisone Chronotherapy — One-Compartment PK Demonstration

Equal-dose comparison of cortisol replacement schedules against a synthetic
healthy circadian rhythm, motivated by personalised chrono-therapy in
Addison's disease (primary adrenal insufficiency).

**Methods demonstration only — not clinical advice.**

## Motivation

Patients with Addison's disease need lifelong glucocorticoid replacement, but
conventional tablet schedules cannot reproduce the circadian rhythm of
endogenous cortisol. Wearable sampling now reveals these rhythms at
20-minute resolution (Upton et al., 2023), and model-based pulsatile infusion
has been proposed as an alternative delivery strategy (Violaris et al., 2021).
This repository asks, at the simplest model level: how much of the mismatch
is a matter of *timing* rather than *dose*?

## Model

One-compartment PK with first-order oral absorption:

    dA_gut/dt = -ka * A_gut
    dC/dt     = (ka * A_gut + R(t)) / V - ke * C

- Oral doses enter the gut compartment as instantaneous events; infusions
  enter plasma directly at rate R(t) (nmol/h).
- Parameters (representative literature values, **not fitted to patient data**):
  V = 35 L, ka = 1.5 /h (Tmax ~ 1.1 h), ke = 0.45 /h (t1/2 ~ 1.5 h), F = 1.
- Solver: fixed-step RK4, dt = 1 min; 3 days simulated, last 24 h scored.

## Healthy reference

5-harmonic Fourier smoothing of representative 24-h cortisol anchor values,
rescaled so its model-implied daily cortisol equivalent is exactly 20 mg
(mean 146 nmol/L; range 34-389 nmol/L). Circadian only — no ultradian pulses.

## Regimens (all 20 mg/day)

1. **Standard tablets** — 10/5/5 mg at 07:00/13:00/19:00.
2. **Circadian tablets** — 10/5/5 mg; morning phase optimised by grid search
   (03:00-08:00, 15-min steps; spacing 4.5 h / 9 h) -> optimal first dose 05:00.
3. **Continuous infusion** — flat rate.
4. **Circadian infusion** — rate proportional to the reference shape.
5. **Model-derived infusion** — feedforward inversion R(t) = V*(C'(t)+ke*C(t)),
   clamped at 0 (clamp never active for this reference).

## Metrics

- **RMSE** vs reference over 24 h (nmol/L).
- **TIR / TAR / TBR**: % time inside / above / below the band
  max(25% of reference, 40 nmol/L).
- **AUC**: equal across regimens by linearity — differences are purely temporal.

## Validation

| Check | Result |
|---|---|
| Single oral dose vs analytic Bateman function | < 0.001% of peak |
| Constant infusion vs analytic saturation curve | < 0.001% of Css |
| Steady-state periodicity (day 2 vs day 3) | 0.0003% |
| AUC spread across regimens | 0.064% |

The same checks run as automated tests (see *Tests* below).

## Results

| Regimen | RMSE (nmol/L) | TIR % | Above % | Below % |
|---|---|---|---|---|
| Standard tablets 07/13/19 | 120.8 | 40.3 | 32.0 | 27.7 |
| Circadian tablets (optimised) | 90.0 | 54.7 | 22.4 | 22.9 |
| Continuous infusion | 115.3 | 16.5 | 53.1 | 30.4 |
| Circadian infusion | 64.9 | 52.0 | 28.5 | 19.4 |
| Model-derived infusion (inversion) | 0.0 | 100.0 | 0.0 | 0.0 |

![Regimens](regimens.png)

**Take-home:** at identical daily dose and exposure, timing alone moves
time-in-range from 16% (flat infusion) to 55% (phase-optimised tablets).
Rhythm reconstruction under this model requires model-derived continuous
delivery, which is the rationale for pump-based chrono-therapy research.

The perfect score of the model-derived infusion (RMSE 0, TIR 100%) holds by
construction: the rate is the exact inverse of the same model that is then
used to score it. Read it as an upper bound under the model's assumptions, not
as a prediction for patients.

## Limitations

- Synthetic circadian-only reference (real cortisol is also ultradian-pulsatile).
- One compartment: no tissue exchange, no CBG binding.
- Linear PK, no ACTH feedback, no stress response.
- Parameters are representative literature values, not fitted to patient data.
- Delivery constraints of real pumps (rate limits, discrete pulses, sensor
  noise) are not modelled.

Natural next steps: fit the parameters to time-series data with uncertainty
quantification, add feedback from ACTH, and optimise a constrained delivery
schedule instead of inverting the reference.

## Reproduce

Requires Python 3.8+.

    pip install -r requirements.txt
    python hydrocortisone_chronotherapy.py

Prints validation and results, and writes `results.csv` and `regimens.png`
to the current folder. Run time is a few seconds.

## Tests

    python test_hydrocortisone_chronotherapy.py

or, if `pytest` is installed, `pytest -q`. The tests check the solver against
the analytic solutions, the dose consistency of the reference, the feasibility
of the inversion, the equal exposure across regimens, and the two headline
claims (earlier morning dosing beats the standard schedule; flat infusion
scores lowest).

## Files

| File | Content |
|---|---|
| `hydrocortisone_chronotherapy.py` | Model, validation, metrics and plotting |
| `test_hydrocortisone_chronotherapy.py` | Automated tests |
| `results.csv` | Metrics table written by the script |
| `regimens.png` | Concentration profiles of the five regimens |
| `requirements.txt` | Python dependencies |
| `LICENSE` | MIT license |

## References

- Violaris IG, et al. (2021). Modelling Hydrocortisone Pharmacokinetics on a
  Subcutaneous Pulsatile Infusion Replacement Strategy in Patients with
  Adrenocortical Insufficiency. *Pharmaceutics* 13(6):769.
  doi:10.3390/pharmaceutics13060769
- Upton TJ, et al. (2023). High-resolution daily profiles of tissue adrenal
  steroids by portable automated collection. *Sci Transl Med* 15(701):eadg8464.
  doi:10.1126/scitranslmed.adg8464
- Zavala E, et al. (2019). Mathematical Modelling of Endocrine Systems.
  *Trends Endocrinol Metab* 30(4):244-257. doi:10.1016/j.tem.2019.01.008

## License

MIT — Mohamed Semri
