#!/usr/bin/env python3
"""
03_compute_mass_posterior.py — Bayesian mass posterior for HD 335406.

f(M) ≈ 0.75 Msun — below Chandrasekhar but not trivially so.
With M1 ~ 2.0 ± 0.5 (G5 III red giant), M2_min ~ 2.5 Msun,
placing the companion right at the NS/mass-gap boundary.

Outputs:
  results/mass_posterior_results.json
  paper/figures/fig_mass_posterior.pdf
"""

import json, os
import numpy as np
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# ─── orbital parameters ──────────────────────────────────────────────
P_DAYS = 808.006
ECC = 0.14999
K1 = 21.005
K1_ERR = 0.079

# ─── primary mass from SpT + luminosity ──────────────────────────────
# SIMBAD: G5 (quality E), luminosity class III inferred from M_V
# M_V ≈ 0.5, L ≈ 60 Lsun → normal RGB star
M1_BEST = 2.0
M1_SIGMA = 0.5

N_DRAWS = 200_000
TOV_MAX = 2.3
NS_MAX = 3.0
BH_THRESHOLD = 5.0


def mass_function(P, K1, e):
    return 1.0385e-7 * (1 - e**2)**1.5 * K1**3 * P


def solve_m2_min(fM, M1):
    def eq(m2):
        return m2**3 / (M1 + m2)**2 - fM
    if eq(0.01) > 0:
        return 0.01
    return brentq(eq, 0.01, 500.0)


def main():
    print('=== Bayesian Mass Posterior for HD 335406 ===\n')

    fM = mass_function(P_DAYS, K1, ECC)
    print(f'  f(M) = {fM:.4f} Msun')
    if fM < 1.44:
        print(f'  ⚠ f(M) < Chandrasekhar (1.44): classification is M1-dependent')

    print(f'\n  M2_min vs M1 (sin i = 1):')
    for m1_test in [1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0]:
        m2 = solve_m2_min(fM, m1_test)
        tag = ''
        if m2 > BH_THRESHOLD:
            tag = '  ← BH'
        elif m2 > NS_MAX:
            tag = '  ← mass gap'
        elif m2 > TOV_MAX:
            tag = '  ← above TOV'
        else:
            tag = '  ← NS allowed'
        print(f'    M1={m1_test:5.1f} → M2_min={m2:.2f}{tag}')

    m2_best = solve_m2_min(fM, M1_BEST)
    m2_low = solve_m2_min(fM, M1_BEST - M1_SIGMA)
    m2_high = solve_m2_min(fM, M1_BEST + M1_SIGMA)
    print(f'\n  Fiducial: M1={M1_BEST:.1f}±{M1_SIGMA:.1f} → '
          f'M2_min=[{m2_low:.2f}, {m2_best:.2f}, {m2_high:.2f}]')

    # Monte Carlo
    print(f'\n  Running MC ({N_DRAWS:,} draws) ...')
    rng = np.random.default_rng(42)

    m1_draws = rng.lognormal(
        mean=np.log(M1_BEST) - 0.5 * (M1_SIGMA / M1_BEST)**2,
        sigma=M1_SIGMA / M1_BEST,
        size=N_DRAWS
    )

    cos_i = rng.uniform(0, 1, N_DRAWS)
    sin_i = np.sqrt(1 - cos_i**2)

    m2_draws = []
    for m1, si in zip(m1_draws, sin_i):
        fM_eff = fM / si**3
        try:
            m2 = brentq(lambda m2: m2**3 / (m1 + m2)**2 - fM_eff,
                        0.01, 5000.0)
            m2_draws.append(m2)
        except (ValueError, RuntimeError):
            continue

    m2_draws = np.array(m2_draws)
    n_valid = len(m2_draws)
    print(f'  Valid samples: {n_valid:,}/{N_DRAWS:,}')

    median = np.median(m2_draws)
    ci68 = np.percentile(m2_draws, [16, 84])
    ci90 = np.percentile(m2_draws, [5, 95])
    p_above_tov = 100 * np.mean(m2_draws > TOV_MAX)
    p_above_ns = 100 * np.mean(m2_draws > NS_MAX)
    p_bh = 100 * np.mean(m2_draws > BH_THRESHOLD)
    p_mg = 100 * np.mean((m2_draws > NS_MAX) & (m2_draws <= BH_THRESHOLD))
    p_ns = 100 * np.mean(m2_draws <= NS_MAX)
    p_tov_ns = 100 * np.mean((m2_draws > TOV_MAX) & (m2_draws <= NS_MAX))

    print(f'\n  Results:')
    print(f'    M2 median      = {median:.2f} Msun')
    print(f'    68% CI         = [{ci68[0]:.2f}, {ci68[1]:.2f}] Msun')
    print(f'    90% CI         = [{ci90[0]:.2f}, {ci90[1]:.2f}] Msun')
    print(f'    P(>TOV, 2.3)   = {p_above_tov:.1f}%')
    print(f'    P(>NS ceiling) = {p_above_ns:.1f}%')
    print(f'    P(BH > 5)      = {p_bh:.1f}%')
    print(f'    P(mass gap 3-5)= {p_mg:.1f}%')
    print(f'    P(TOV-NS, 2.3-3) = {p_tov_ns:.1f}%')
    print(f'    P(NS ≤ 3)      = {p_ns:.1f}%')

    basedir = os.path.dirname(__file__)
    results = {
        'mass_function_msun': round(fM, 4),
        'fM_below_chandrasekhar': fM < 1.44,
        'M1_best': M1_BEST,
        'M1_sigma': M1_SIGMA,
        'M1_method': 'SpT G5 + M_V calibration → G5 III',
        'M2_min_fiducial': round(m2_best, 2),
        'M2_min_range': [round(m2_low, 2), round(m2_high, 2)],
        'MC_draws': N_DRAWS,
        'MC_valid': n_valid,
        'M2_median': round(median, 2),
        'M2_68ci': [round(ci68[0], 2), round(ci68[1], 2)],
        'M2_90ci': [round(ci90[0], 2), round(ci90[1], 2)],
        'P_above_TOV_percent': round(p_above_tov, 1),
        'P_above_NS_percent': round(p_above_ns, 1),
        'P_BH_percent': round(p_bh, 1),
        'P_massgap_percent': round(p_mg, 1),
        'P_NS_percent': round(p_ns, 1),
    }
    outpath = os.path.join(basedir, '..', 'results',
                           'mass_posterior_results.json')
    with open(outpath, 'w') as f:
        json.dump(results, f, indent=2)
    print(f'\n  ✓ Saved: {outpath}')

    # Figure
    figpath = os.path.join(basedir, '..', 'paper', 'figures',
                           'fig_mass_posterior.pdf')
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

    m1_grid = np.linspace(0.5, 8, 300)
    m2min_grid = [solve_m2_min(fM, m1) for m1 in m1_grid]
    ax1.plot(m1_grid, m2min_grid, 'b-', lw=2)
    ax1.axhline(BH_THRESHOLD, color='red', ls='--', alpha=0.7,
                label=r'$M_2 = 5\,M_\odot$ (BH threshold)')
    ax1.axhline(NS_MAX, color='orange', ls='--', alpha=0.7,
                label=r'$M_2 = 3\,M_\odot$ (NS ceiling)')
    ax1.axhline(TOV_MAX, color='goldenrod', ls=':', alpha=0.7,
                label=r'$M_2 = 2.3\,M_\odot$ (TOV)')
    ax1.axvspan(M1_BEST - M1_SIGMA, M1_BEST + M1_SIGMA, alpha=0.15,
                color='blue', label=f'$M_1 = {M1_BEST:.1f} \\pm {M1_SIGMA:.1f}$')
    ax1.axvline(M1_BEST, color='blue', ls=':', alpha=0.5)
    ax1.fill_between(m1_grid, NS_MAX, BH_THRESHOLD, alpha=0.08,
                     color='purple', label='Mass gap (3–5 $M_\\odot$)')
    ax1.set_xlabel(r'$M_1$ ($M_\odot$)', fontsize=12)
    ax1.set_ylabel(r'$M_{2,\mathrm{min}}$ ($M_\odot$)', fontsize=12)
    ax1.set_title(r'Minimum companion mass vs $M_1$')
    ax1.legend(fontsize=7, loc='upper left')
    ax1.set_xlim(0.5, 8)
    ax1.set_ylim(0, 7)

    bins = np.linspace(0.5, 30, 100)
    ax2.hist(m2_draws[m2_draws < 30], bins=bins, density=True,
             color='steelblue', alpha=0.7, edgecolor='navy', lw=0.3)
    ax2.axvline(BH_THRESHOLD, color='red', ls='--', lw=2,
                label=f'BH threshold (5 $M_\\odot$)')
    ax2.axvline(NS_MAX, color='orange', ls='--', lw=1.5,
                label=f'NS ceiling (3 $M_\\odot$)')
    ax2.axvline(TOV_MAX, color='goldenrod', ls=':', lw=1.5,
                label=f'TOV limit (2.3 $M_\\odot$)')
    ax2.axvline(median, color='black', ls='-', lw=2,
                label=f'Median = {median:.1f} $M_\\odot$')
    ax2.axvspan(NS_MAX, BH_THRESHOLD, alpha=0.08, color='purple',
                label='Mass gap')
    ax2.axvspan(ci68[0], ci68[1], alpha=0.15, color='green',
                label=f'68% CI [{ci68[0]:.1f}, {ci68[1]:.1f}]')
    ax2.text(0.97, 0.95,
             f'$P(>\\mathrm{{TOV}}) = {p_above_tov:.1f}\\%$\n'
             f'$P(>\\mathrm{{NS}}) = {p_above_ns:.1f}\\%$\n'
             f'$P(\\mathrm{{mass\\ gap}}) = {p_mg:.1f}\\%$\n'
             f'$P(\\mathrm{{BH}}) = {p_bh:.1f}\\%$',
             transform=ax2.transAxes, ha='right', va='top', fontsize=10,
             bbox=dict(boxstyle='round', fc='lightyellow'))
    ax2.set_xlabel(r'$M_2$ ($M_\odot$)', fontsize=12)
    ax2.set_ylabel('Probability density', fontsize=12)
    ax2.set_title(f'Inclination-debiased mass posterior ({N_DRAWS//1000}K draws)')
    ax2.legend(fontsize=7)
    ax2.set_xlim(0.5, 30)

    fig.suptitle('HD 335406 — Companion Mass Constraints',
                 fontsize=13, fontweight='bold')
    plt.tight_layout()
    fig.savefig(figpath, dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f'  ✓ Figure saved: {figpath}')


if __name__ == '__main__':
    main()
