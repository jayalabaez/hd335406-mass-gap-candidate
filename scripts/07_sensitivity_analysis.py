#!/usr/bin/env python3
"""
07_sensitivity_analysis.py — Prior sensitivity for HD 335406.

Tests how P(M2 > threshold) varies with M1 assumptions.
Key difference from HD 147438: M1 is lower (~2.0) and less certain,
so M2 classification is highly sensitive to M1 prior.

Outputs:
  results/sensitivity_results.json
"""

import json, os
import numpy as np
from scipy.optimize import brentq

# ─── orbital parameters ──────────────────────────────────────────────
P_DAYS = 808.006
ECC = 0.14999
K1 = 21.005

N_DRAWS = 50_000
TOV = 2.3
NS_CEIL = 3.0
BH_THRESH = 5.0


def mass_function(P, K1, e):
    return 1.0385e-7 * (1 - e**2)**1.5 * K1**3 * P


def solve_m2_min(fM, M1):
    def eq(m2):
        return m2**3 / (M1 + m2)**2 - fM
    return brentq(eq, 0.01, 500.0)


def run_mc(fM, m1_cent, m1_sig, threshold, n=N_DRAWS):
    rng = np.random.default_rng(42)
    m1_draws = rng.lognormal(
        mean=np.log(m1_cent) - 0.5 * (m1_sig / m1_cent)**2,
        sigma=m1_sig / m1_cent,
        size=n
    )
    cos_i = rng.uniform(0, 1, n)
    sin_i = np.sqrt(1 - cos_i**2)
    sin_i = np.clip(sin_i, 0.05, 1.0)  # avoid extreme face-on

    m2_draws = []
    for m1, si in zip(m1_draws, sin_i):
        fM_eff = fM / si**3
        if fM_eff > 200:
            continue
        try:
            m2 = brentq(lambda m2: m2**3 / (m1 + m2)**2 - fM_eff,
                        0.01, 500.0)
            m2_draws.append(m2)
        except (ValueError, RuntimeError):
            continue

    m2 = np.array(m2_draws)
    p = 100 * np.mean(m2 > threshold)
    med = np.median(m2)
    ci68 = np.percentile(m2, [16, 84])
    return p, med, ci68


def main():
    print('=== Sensitivity Analysis for HD 335406 ===\n')

    fM = mass_function(P_DAYS, K1, ECC)
    print(f'  f(M) = {fM:.4f} Msun\n')

    configs = [
        # (label, M1, sigma, threshold)
        ('> 2.3 (TOV), M1=2.0±0.5 (fiducial)',   2.0, 0.5, TOV),
        ('> 3.0 (NS),  M1=2.0±0.5 (fiducial)',    2.0, 0.5, NS_CEIL),
        ('> 5.0 (BH),  M1=2.0±0.5 (fiducial)',    2.0, 0.5, BH_THRESH),
        ('> 2.3 (TOV), M1=1.5±0.3 (lower)',       1.5, 0.3, TOV),
        ('> 2.3 (TOV), M1=2.5±0.5 (upper)',       2.5, 0.5, TOV),
        ('> 2.3 (TOV), M1=3.0±0.8 (generous)',    3.0, 0.8, TOV),
        ('> 3.0 (NS),  M1=1.5±0.3 (lower)',       1.5, 0.3, NS_CEIL),
        ('> 3.0 (NS),  M1=2.5±0.5 (upper)',       2.5, 0.5, NS_CEIL),
        ('> 3.0 (NS),  M1=3.2±0.8 (pipeline)',    3.2, 0.8, NS_CEIL),
        ('> 2.3 (TOV), M1=2.0±1.0 (wide)',        2.0, 1.0, TOV),
    ]

    results_list = []
    print(f'  {"Configuration":<45s} {"P(>thr)":>8s} {"Median":>7s} {"68% CI":>16s}')
    print(f'  {"-"*45} {"-"*8} {"-"*7} {"-"*16}')

    for label, m1, sig, thr in configs:
        p, med, ci = run_mc(fM, m1, sig, thr)
        print(f'  {label:<45s} {p:7.1f}% {med:6.2f}  [{ci[0]:.2f}, {ci[1]:.2f}]')
        results_list.append({
            'label': label,
            'M1': m1,
            'M1_sigma': sig,
            'threshold': thr,
            'P_above_threshold': round(p, 1),
            'M2_median': round(med, 2),
            'M2_68ci': [round(ci[0], 2), round(ci[1], 2)],
        })

    basedir = os.path.dirname(__file__)
    results = {
        'target': 'HD 335406',
        'mass_function': round(fM, 4),
        'configurations': results_list,
    }
    outpath = os.path.join(basedir, '..', 'results', 'sensitivity_results.json')
    with open(outpath, 'w') as f:
        json.dump(results, f, indent=2)
    print(f'\n  ✓ Saved: {outpath}')


if __name__ == '__main__':
    main()
