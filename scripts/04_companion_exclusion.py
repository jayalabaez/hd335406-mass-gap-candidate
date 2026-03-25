#!/usr/bin/env python3
"""
04_companion_exclusion.py — Photometric companion exclusion for HD 335406.

For a G5 III primary (Teff ~ 5100 K), even modest MS companions are
detectable because they would be hotter than the primary and dominate
in the blue.

Outputs:
  results/companion_exclusion_results.json
  paper/figures/fig_companion_exclusion.pdf
"""

import json, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# Constants
SIGMA_SB = 5.670e-8
L_SUN = 3.828e26
R_SUN = 6.957e8
T_SUN = 5772.0

# Primary parameters (from script 02)
T1 = 5100       # K (G5 III)
L1_LSUN = 60.0  # From SED analysis
R1 = R_SUN * np.sqrt(L1_LSUN) * (T_SUN / T1)**2  # Stefan-Boltzmann

# Minimum companion mass
M2_MIN = 2.5  # Msun (at M1=2.0)

# Photometric bands
BANDS = {
    'G':  {'lam': 0.622e-6, 'frac_err': 0.01},
    'BP': {'lam': 0.511e-6, 'frac_err': 0.01},
    'RP': {'lam': 0.777e-6, 'frac_err': 0.01},
    'J':  {'lam': 1.235e-6, 'frac_err': 0.02},
    'H':  {'lam': 1.662e-6, 'frac_err': 0.02},
    'Ks': {'lam': 2.159e-6, 'frac_err': 0.02},
}

# MS relationships
def ms_teff(m):
    if m < 0.45:
        return 3200 + 1500 * m
    elif m < 2.0:
        return 3700 + 2400 * (m - 0.45)
    elif m < 7.0:
        return 7430 + 3000 * (m - 2.0)
    else:
        return 22430 + 2000 * (m - 7.0)

def ms_luminosity(m):
    if m < 0.43:
        return 0.23 * m**2.3
    elif m < 2.0:
        return m**4.0
    elif m < 20:
        return 1.4 * m**3.5
    else:
        return 32000 * m

def ms_radius(m):
    """Return radius in R_SUN."""
    L = ms_luminosity(m)
    T = ms_teff(m)
    return np.sqrt(L * L_SUN / (4 * np.pi * SIGMA_SB * T**4)) / R_SUN


def planck_ratio(T1, T2, lam):
    h = 6.626e-34
    c = 3e8
    k = 1.381e-23
    x1 = h * c / (lam * k * T1)
    x2 = h * c / (lam * k * T2)
    if x1 > 500 or x2 > 500:
        return 0
    B1 = 1.0 / (np.exp(x1) - 1)
    B2 = 1.0 / (np.exp(x2) - 1)
    return B2 / B1 if B1 > 0 else 0


def main():
    print('=== Companion Exclusion Analysis for HD 335406 ===\n')

    T2 = ms_teff(M2_MIN)
    L2 = ms_luminosity(M2_MIN)
    R2 = ms_radius(M2_MIN)
    R1_rsun = R1 / R_SUN

    print(f'  Primary: G5 III, T1 = {T1} K, L1 = {L1_LSUN:.0f} L☉, R1 = {R1_rsun:.1f} R☉')
    print(f'  Hypothetical companion at M2_min = {M2_MIN:.1f} M☉:')
    print(f'    T2 = {T2:.0f} K, L2 = {L2:.1f} L☉, R2 = {R2:.2f} R☉')
    print(f'    L_ratio = L2/L1 = {L2/L1_LSUN:.3f} = {100*L2/L1_LSUN:.1f}%')

    comp_hotter = T2 > T1
    print(f'    Companion hotter than primary: {comp_hotter}')
    if comp_hotter:
        print(f'    ⚠ Companion would DOMINATE in blue bands!')

    # Band-by-band flux ratio
    print(f'\n  Band-by-band flux ratios (companion/primary):')
    flux_ratios = {}
    detectable = {}
    threshold = 0.01  # 1% flux contribution
    for band, info in BANDS.items():
        spectral_ratio = planck_ratio(T1, T2, info['lam'])
        area_ratio = (R2 * R_SUN / R1)**2
        flux_ratio = spectral_ratio * area_ratio
        flux_ratios[band] = flux_ratio
        det = flux_ratio > threshold
        detectable[band] = det
        pct = flux_ratio * 100
        label = 'EASILY DETECTABLE' if pct > 10 else ('DETECTABLE' if det else 'hidden')
        print(f'    {band:3s}: {pct:8.1f}%  ({label})')

    # Find maximum hidden mass
    m_grid = np.linspace(0.1, 5.0, 500)
    max_hidden = 0.1
    for m in m_grid:
        T2_test = ms_teff(m)
        L2_test = ms_luminosity(m)
        R2_test = ms_radius(m)
        max_ratio = 0
        for band, info in BANDS.items():
            sr = planck_ratio(T1, T2_test, info['lam'])
            ar = (R2_test * R_SUN / R1)**2
            fr = sr * ar
            if fr > max_ratio:
                max_ratio = fr
        if max_ratio < threshold:
            max_hidden = m

    exclusion_factor = M2_MIN / max_hidden if max_hidden > 0 else float('inf')
    L2_min = ms_luminosity(M2_MIN)

    print(f'\n  Maximum hidden MS mass:  {max_hidden:.2f} M☉')
    print(f'  M2_min:                  {M2_MIN:.1f} M☉')
    print(f'  Exclusion factor:        {exclusion_factor:.0f}×')
    print(f'  Companion luminosity:    {L2_min:.1f} L☉')

    basedir = os.path.dirname(__file__)
    results = {
        'target': 'HD 335406',
        'T1_K': T1,
        'L1_Lsun': L1_LSUN,
        'R1_Rsun': round(R1_rsun, 1),
        'M2_min_Msun': M2_MIN,
        'T2_comp_K': round(T2, 0),
        'L2_comp_Lsun': round(L2, 1),
        'L_ratio': round(L2 / L1_LSUN, 4),
        'companion_hotter_than_primary': comp_hotter,
        'flux_ratios': {b: round(v, 4) for b, v in flux_ratios.items()},
        'all_bands_detectable': all(detectable.values()),
        'max_hidden_MS_Msun': round(max_hidden, 2),
        'exclusion_factor': round(exclusion_factor, 1),
        'detection_threshold': threshold,
    }
    outpath = os.path.join(basedir, '..', 'results',
                           'companion_exclusion_results.json')
    with open(outpath, 'w') as f:
        json.dump(results, f, indent=2)
    print(f'\n  ✓ Saved: {outpath}')

    # Figure
    figpath = os.path.join(basedir, '..', 'paper', 'figures',
                           'fig_companion_exclusion.pdf')
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

    bands_list = list(BANDS.keys())
    ratios_pct = [flux_ratios[b] * 100 for b in bands_list]
    colors = ['red' if r > 10 else 'orange' if r > 1 else 'gray'
              for r in ratios_pct]
    ax1.bar(bands_list, ratios_pct, color=colors, alpha=0.8, edgecolor='black')
    ax1.axhline(1, color='red', ls='--', lw=1.5, label='1% threshold')
    ax1.set_ylabel('Companion/Primary flux (%)')
    ax1.set_xlabel('Band')
    ax1.set_title(f'Flux ratios at M₂ = {M2_MIN:.1f} M☉')
    ax1.legend()
    ax1.set_yscale('log')

    masses = np.linspace(0.3, 4.0, 200)
    max_flux = []
    for m in masses:
        t2 = ms_teff(m)
        r2 = ms_radius(m)
        fmax = 0
        for info in BANDS.values():
            sr = planck_ratio(T1, t2, info['lam'])
            ar = (r2 * R_SUN / R1)**2
            fmax = max(fmax, sr * ar)
        max_flux.append(fmax * 100)

    ax2.plot(masses, max_flux, 'b-', lw=2)
    ax2.axhline(1, color='red', ls='--', lw=1.5, label='1% threshold')
    ax2.axvline(M2_MIN, color='green', ls='--', lw=1.5,
                label=f'M₂,min = {M2_MIN:.1f} M☉')
    ax2.axvline(max_hidden, color='purple', ls=':', lw=1.5,
                label=f'Max hidden = {max_hidden:.2f} M☉')
    ax2.set_xlabel('Companion mass (M☉)')
    ax2.set_ylabel('Max flux ratio (%)')
    ax2.set_title('Companion detectability')
    ax2.set_yscale('log')
    ax2.legend(fontsize=8)

    fig.suptitle(f'HD 335406 — Luminous Companion Exclusion '
                 f'(factor {exclusion_factor:.0f}×)',
                 fontsize=12, fontweight='bold')
    plt.tight_layout()
    fig.savefig(figpath, dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f'  ✓ Figure saved: {figpath}')


if __name__ == '__main__':
    main()
