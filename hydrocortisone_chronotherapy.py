"""
hydrocortisone_chronotherapy.py

One-compartment pharmacokinetic (PK) demonstration of cortisol replacement
timing in Addison's disease. Five regimens deliver the SAME 20 mg/day of
hydrocortisone; because the model is linear, all share the same 24-h AUC,
so differences in matching a healthy circadian reference are purely temporal.

Regimens:
  1. Standard tablets (07:00 / 13:00 / 19:00)
  2. Circadian-timed tablets (phase optimised by grid search)
  3. Continuous infusion (flat rate)
  4. Circadian-modulated infusion (rate proportional to reference shape)
  5. Model-derived infusion (feedforward inversion R = V * (C' + ke*C))

Validation: RK4 solver benchmarked against the analytic Bateman function
(single oral dose) and the analytic constant-infusion solution; steady-state
periodicity and equal-AUC checks across regimens.

Methods demonstration only -- NOT clinical advice. Parameters are
representative literature values, not fitted to patient data.
See README.md for assumptions, limitations and references.

Author: Mohamed Semri | License: MIT
Requires: numpy, matplotlib
"""

import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ------------------------- parameters -------------------------------------
MW_HC   = 362.46            # g/mol, hydrocortisone molar mass
NMOL_MG = 1e6 / MW_HC       # nmol per mg (~2759)
V       = 35.0              # L, apparent volume of distribution
KA      = 1.5               # 1/h, oral absorption rate (Tmax ~ 1.1 h)
KE      = 0.45              # 1/h, elimination rate (t1/2 ~ 1.5 h)
F_ORAL  = 1.0               # oral bioavailability (near-complete)
DOSE_MG = 20.0              # mg/day, identical for every regimen
DT      = 1.0 / 60.0        # h, RK4 time step (1 minute)
DAYS    = 3                 # simulate 3 days; score the last 24 h
# NumPy >= 2.0 renamed trapz -> trapezoid, and newer releases removed trapz.
trapz   = np.trapezoid if hasattr(np, "trapezoid") else np.trapz

# ------------- synthetic healthy circadian reference -----------------------
# 5-harmonic Fourier smoothing of representative 24-h cortisol anchor values
# (nmol/L at 00:00, 02:00, ..., 22:00). The mean is rescaled to DOSE_MG's
# model-implied 24-h mean, so the reference is exactly dose-consistent.
ANCHORS  = np.array([70, 65, 140, 300, 420, 330, 240, 170, 120, 90, 75, 70.0])
HARM     = 5
_F       = np.fft.rfft(ANCHORS) / len(ANCHORS)
MEAN_TGT = DOSE_MG * NMOL_MG / (V * KE * 24)      # = 146.0 nmol/L

def target(t):
    """Healthy reference concentration (nmol/L) at clock time t (h)."""
    t = np.asarray(t, float); w = 2 * np.pi * t / 24
    c = np.full_like(t, MEAN_TGT)
    for k in range(1, HARM + 1):
        c += 2 * (_F[k].real * np.cos(k * w) - _F[k].imag * np.sin(k * w))
    return c

def target_dot(t):
    """Time derivative of the reference (nmol/L/h)."""
    t = np.asarray(t, float); w = 2 * np.pi * t / 24
    c = np.zeros_like(t)
    for k in range(1, HARM + 1):
        c += 2 * k * (2 * np.pi / 24) * (-_F[k].real * np.sin(k * w)
                                         - _F[k].imag * np.cos(k * w))
    return c

# ------------------------- RK4 simulator ----------------------------------
def simulate(doses=(), rate=None, days=DAYS):
    """One-compartment PK: dA/dt = -ka*A ; dC/dt = (ka*A + R(t))/V - ke*C.
    Oral doses are instantaneous gut-compartment events; infusion rate R(t)
    in nmol/h. Returns plasma concentration sampled each minute."""
    n = int(round(days * 24 / DT)); Ag = 0.0; C = 0.0
    events = {}
    for td, mg in doses:
        for d in range(int(days) + 1):
            i = int(round((td + 24 * d) / DT))
            if 0 <= i < n:
                events[i] = events.get(i, 0.0) + mg * NMOL_MG * F_ORAL
    R = rate if rate is not None else (lambda t: 0.0)
    out = np.empty(n)
    for i in range(n):
        if i in events:
            Ag += events[i]
        t = i * DT
        def f(t, Ag, C):
            return -KA * Ag, (KA * Ag + R(t)) / V - KE * C
        k1a, k1c = f(t, Ag, C)
        k2a, k2c = f(t + DT/2, Ag + DT/2*k1a, C + DT/2*k1c)
        k3a, k3c = f(t + DT/2, Ag + DT/2*k2a, C + DT/2*k2c)
        k4a, k4c = f(t + DT,   Ag + DT*k3a,   C + DT*k3c)
        Ag += DT/6 * (k1a + 2*k2a + 2*k3a + k4a)
        C  += DT/6 * (k1c + 2*k2c + 2*k3c + k4c)
        out[i] = C
    return out

# ------------------------- validation -------------------------------------
def validate():
    """Benchmark RK4 against closed-form solutions. Returns error percentages."""
    # (1) single 10 mg oral dose vs Bateman function
    sim = simulate(doses=[(0.0, 10.0)], days=0.5)
    t = (np.arange(len(sim)) + 1) * DT
    exact = (10 * NMOL_MG * F_ORAL * KA / (V * (KA - KE))) * (np.exp(-KE*t) - np.exp(-KA*t))
    e_bateman = float(np.max(np.abs(sim - exact)) / exact.max() * 100)
    assert e_bateman < 0.5, "Bateman benchmark failed"
    # (2) constant infusion vs analytic saturation curve
    sim = simulate(rate=lambda t: 1000.0, days=1)
    t = (np.arange(len(sim)) + 1) * DT
    exact = 1000.0 / (V * KE) * (1 - np.exp(-KE * t))
    e_infusion = float(np.max(np.abs(sim - exact)) / exact.max() * 100)
    assert e_infusion < 0.1, "infusion benchmark failed"
    return e_bateman, e_infusion

# ------------------------- metrics ----------------------------------------
def metrics(sim):
    """Score the last 24 h against the reference.
    Band = max(25% of reference, 40 nmol/L); TIR/TAR/TBR in %; AUC in nmol*h/L."""
    c = sim[-1440:]; tt = (np.arange(1440) + 1) * DT
    ref = target(tt); band = np.maximum(0.25 * ref, 40.0); d = c - ref
    return (float(np.sqrt(np.mean(d * d))),
            float(np.mean(np.abs(d) <= band) * 100),
            float(np.mean(d > band) * 100),
            float(np.mean(d < -band) * 100),
            float(trapz(c, dx=DT)))

# ------------------------- main -------------------------------------------
def main():
    e1, e2 = validate()
    print(f"[validate] Bateman single-dose error : {e1:.4f}% of peak  (<0.5% PASS)")
    print(f"[validate] constant-infusion error   : {e2:.4f}% of Css   (<0.1% PASS)")
    tg = target(np.arange(0, 24, DT))
    feas = float(np.min(target_dot(np.arange(0, 24, DT)) + KE * tg))
    print(f"[reference] mean {tg.mean():.1f}, range {tg.min():.1f}-{tg.max():.1f} nmol/L; "
          f"inversion feasibility min(C' + ke*C) = {feas:.2f} >= 0")

    D = DOSE_MG
    standard = [(7.0, 0.5*D), (13.0, 0.25*D), (19.0, 0.25*D)]
    # grid search over the morning-dose phase (spacing fixed at 4.5 h / 9 h)
    best = None
    for t0 in np.arange(3.0, 8.01, 0.25):
        doses = [(float(t0), 0.5*D), (float(t0)+4.5, 0.25*D), (float(t0)+9.0, 0.25*D)]
        r = metrics(simulate(doses=doses))[0]
        if best is None or r < best[0]:
            best = (r, float(t0), doses)
    print(f"[optimise] circadian tablet phase: first dose {best[1]:.2f} h "
          f"(RMSE {best[0]:.1f} nmol/L)")
    regimens = [
        ("Standard tablets 07/13/19",        standard, None),
        ("Circadian tablets (optimised)",    best[2],  None),
        ("Continuous infusion",              (),       lambda t: D * NMOL_MG / 24),
        ("Circadian infusion",               (),       lambda t: (D * NMOL_MG / 24) * target(t) / MEAN_TGT),
        ("Model-derived infusion (inverse)", (),       lambda t: V * np.maximum(0.0, target_dot(t) + KE * target(t))),
    ]
    rows = []
    for name, doses, rate in regimens:
        s = simulate(doses=doses, rate=rate)
        rmse, tir, tar, tbr, auc = metrics(s)
        if rate is None:
            delivered = sum(m for _, m in doses)
        else:
            delivered = float(trapz(np.array([rate(x) for x in np.arange(1441) * DT]), dx=DT) / NMOL_MG)
        rows.append((name, rmse, tir, tar, tbr, auc, delivered))

    # cross-regimen sanity checks
    s = simulate(doses=standard)
    per = float(np.max(np.abs(s[1440:2880] - s[2880:4320])) / s[-1440:].max() * 100)
    assert per < 0.1, "steady state not reached"
    aucs = [r[5] for r in rows]
    spread = (max(aucs) - min(aucs)) / np.mean(aucs) * 100
    assert spread < 0.5, "AUC mismatch across regimens"
    print(f"[validate] steady-state periodicity  : {per:.5f}%  (<0.1% PASS)")
    print(f"[validate] equal-AUC spread          : {spread:.3f}%  (<0.5% PASS)")

    print("\n%-36s %8s %8s %8s %8s %9s %8s" %
          ("Regimen", "RMSE", "TIR%", "Above%", "Below%", "AUC", "Dose mg"))
    for name, rmse, tir, tar, tbr, auc, dv in rows:
        print("%-36s %8.1f %8.1f %8.1f %8.1f %9.0f %8.2f" %
              (name, rmse, tir, tar, tbr, auc, dv))

    with open("results.csv", "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["regimen", "rmse_nmol_per_L", "tir_pct", "tar_pct", "tbr_pct",
                    "auc_nmol_h_per_L", "delivered_mg"])
        for r in rows:
            w.writerow([r[0]] + [round(x, 3) for x in r[1:]])

    tt = (np.arange(1440) + 1) * DT
    plt.figure(figsize=(9, 5))
    plt.plot(tt, target(tt), "k--", lw=2, label="Healthy reference (synthetic)")
    for (name, doses, rate), _ in zip(regimens, rows):
        plt.plot(tt, simulate(doses=doses, rate=rate)[-1440:], lw=1.4, label=name)
    plt.xlim(0, 24); plt.xticks(range(0, 25, 3)); plt.grid(alpha=0.3)
    plt.xlabel("Clock hour (h)"); plt.ylabel("Plasma hydrocortisone (nmol/L)")
    plt.title("Equal 20 mg/day hydrocortisone: timing determines rhythm match")
    plt.legend(fontsize=8, loc="upper right"); plt.tight_layout()
    plt.savefig("regimens.png", dpi=150)
    print("\nWrote results.csv and regimens.png")

if __name__ == "__main__":
    main()
