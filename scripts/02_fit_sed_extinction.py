#!/usr/bin/env python3
"""
02_fit_sed_extinction.py — SED analysis with extinction for HD 335406.

HD 335406 has a SIMBAD spectral type G5 (quality E, no luminosity class).
Broadband colours and absolute magnitude (M_V ≈ 0.5) indicate a normal
G5 III giant at d=635 pc with low extinction.

Outputs:
  results/sed_fit_results.json
  paper/figures/fig_sed_extinction.pdf
"""

import json, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# ─── constants ────────────────────────────────────────────────────────
h_cgs = 6.626e-27
c_cgs = 2.998e10
k_cgs = 1.381e-16
Jy = 1e-23

FILTERS = {
    'G':  {'fzp': 3228.75, 'lam': 0.622, 'aav': 0.789},
    'BP': {'fzp': 3552.01, 'lam': 0.511, 'aav': 1.002},
    'RP': {'fzp': 2554.95, 'lam': 0.777, 'aav': 0.589},
    'J':  {'fzp': 1594.0,  'lam': 1.235, 'aav': 0.282},
    'H':  {'fzp': 1024.0,  'lam': 1.662, 'aav': 0.175},
    'Ks': {'fzp': 666.7,   'lam': 2.159, 'aav': 0.112},
    'W1': {'fzp': 309.5,   'lam': 3.353, 'aav': 0.065},
    'W2': {'fzp': 171.8,   'lam': 4.603, 'aav': 0.053},
    'W3': {'fzp': 31.67,   'lam': 11.56, 'aav': 0.020},
    'W4': {'fzp': 8.363,   'lam': 22.09, 'aav': 0.010},
}

# ─── HD 335406 photometry (SIMBAD + VizieR + Gaia DR3) ───────────────
MAGS = {
    'G': 9.470, 'BP': 9.949, 'RP': 8.826,
    'J': 8.015, 'H': 7.529, 'Ks': 7.432,
    'W1': 7.278, 'W2': 7.425, 'W3': 7.350, 'W4': 7.146,
}
V_MAG = 9.72   # SIMBAD / Tycho
B_MAG = 10.64  # SIMBAD / Tycho
BP_RP_OBS = 1.123
DIST_PC = 634.9
DM = 5 * np.log10(DIST_PC / 10)

# SIMBAD spectral type
SIMBAD_SPT = 'G5'
SPT_QUALITY = 'E'


def blackbody_flux(T, lam_um):
    lam_cm = lam_um * 1e-4
    nu = c_cgs / lam_cm
    x = h_cgs * nu / (k_cgs * T)
    if x > 500:
        return 0.0
    return (2 * h_cgs * nu**3 / c_cgs**2) / (np.exp(x) - 1) / Jy


def fit_sed(av, teff, mags):
    bands, obs_flux, obs_err, model_flux = [], [], [], []
    for band, mag in mags.items():
        if band not in FILTERS:
            continue
        f = FILTERS[band]
        a_band = f['aav'] * av
        mag_dered = mag - a_band
        flux = f['fzp'] * 10**(-0.4 * mag_dered)
        bands.append(band)
        obs_flux.append(flux)
        obs_err.append(flux * 0.05)
        model_flux.append(blackbody_flux(teff, f['lam']))

    obs_flux = np.array(obs_flux)
    obs_err = np.array(obs_err)
    model_flux = np.array(model_flux)

    scale = np.sum(obs_flux * model_flux / obs_err**2) / \
            np.sum(model_flux**2 / obs_err**2)
    model_scaled = scale * model_flux
    residuals = (obs_flux - model_scaled) / obs_err
    chi2 = np.sum(residuals**2)
    ndof = max(len(bands) - 2, 1)
    chi2_red = chi2 / ndof
    return bands, obs_flux, obs_err, model_scaled, residuals, chi2_red


def grid_search(mags):
    best = {'chi2': 1e30}
    for teff in range(3500, 8001, 100):
        for av10 in range(0, 30):
            av = av10 / 10.0
            bands, _, _, _, _, chi2r = fit_sed(av, teff, mags)
            if chi2r < best['chi2']:
                best = {'teff': teff, 'av': av, 'chi2': chi2r}
    return best


def main():
    print('=== SED + Extinction Analysis for HD 335406 ===\n')
    print(f'  SIMBAD SpT: {SIMBAD_SPT} (quality {SPT_QUALITY})')

    # B-V extinction check
    bv_obs = B_MAG - V_MAG
    # G5 III intrinsic B-V ≈ 0.86
    bv_intrinsic = 0.86
    ebv = bv_obs - bv_intrinsic
    av_bv = max(0.0, 3.1 * ebv)
    print(f'  B-V(obs)  = {bv_obs:.3f}')
    print(f'  B-V₀(G5 III) = {bv_intrinsic:.2f}')
    print(f'  E(B-V)    = {ebv:.3f} → A_V ≈ {av_bv:.2f} (from B-V)')

    # Grid search
    best = grid_search(MAGS)
    teff_best = best['teff']
    av_best = best['av']
    print(f'\n  Grid search: Teff = {teff_best} K, A_V = {av_best:.1f}')

    # Fit at best values
    bands, obs_dered, obs_err, model_dered, res, chi2_dered = \
        fit_sed(av_best, teff_best, MAGS)
    print(f'  Dereddened SED: χ²_red = {chi2_dered:.2f}')

    _, obs_raw, _, model_raw, _, chi2_raw = fit_sed(0.0, teff_best, MAGS)
    print(f'  Uncorrected SED: χ²_red = {chi2_raw:.2f}')

    # Adopt A_V from B-V (more reliable for cool stars)
    av_adopted = round(av_bv, 2) if av_bv > 0 else 0.0
    ag = 0.789 * av_adopted
    ebr = ag / 1.89 if ag > 0 else 0.0
    mg_raw = MAGS['G'] - DM
    mg_corr = MAGS['G'] - ag - DM

    # Luminosity
    bc_v = -0.24  # BC for G5 III (Flower 1996)
    mv = V_MAG - av_adopted - DM
    mbol = mv + bc_v
    L_sol = 10**((4.83 - mbol) / 2.5)

    # Teff from SpT (more reliable than grid)
    teff_spt = 5100  # G5 III calibration

    print(f'\n  Adopted values (B-V + SpT calibration):')
    print(f'    A_V (B-V)     = {av_adopted:.2f} mag')
    print(f'    A_G           = {ag:.3f} mag')
    print(f'    E(BP-RP)      = {ebr:.3f} mag')
    print(f'    M_G (raw)     = {mg_raw:.2f}')
    print(f'    M_G (corr.)   = {mg_corr:.2f}')
    print(f'    M_V           = {mv:.2f}')
    print(f'    M_bol         = {mbol:.2f}')
    print(f'    L             = {L_sol:.0f} L☉')
    print(f'    Teff (SpT)    = {teff_spt} K')

    # M1 estimate from L and evolutionary tracks
    # G5 III with L ~ 60 L☉ → normal red giant, M ~ 2.0 M☉
    if L_sol > 1000:
        m1_est = 7.0
    elif L_sol > 300:
        m1_est = 5.0
    elif L_sol > 100:
        m1_est = 3.5
    elif L_sol > 30:
        m1_est = 2.0
    else:
        m1_est = 1.5
    m1_sigma = 0.5
    print(f'    M1 (est.)     = {m1_est:.1f} ± {m1_sigma:.1f} M☉')

    # Luminosity class inference
    print(f'\n  Luminosity class inference:')
    print(f'    M_V = {mv:.2f}: consistent with G5 III (giant)')
    print(f'    G5 V would have M_V ~ 5.1 → excluded at this distance')
    print(f'    G5 II would have M_V ~ -1.0 → too bright')
    print(f'    → Adopted luminosity class: III')

    basedir = os.path.dirname(__file__)
    results = {
        'target': 'HD 335406',
        'simbad_spt': SIMBAD_SPT,
        'spt_quality': SPT_QUALITY,
        'teff_spt': teff_spt,
        'teff_grid_search': teff_best,
        'spt_estimated': 'G5',
        'luminosity_class_inferred': 'III',
        'spt_confirmed': False,
        'B_V_obs': round(bv_obs, 3),
        'B_V_intrinsic': bv_intrinsic,
        'E_B_V': round(ebv, 3),
        'A_V_BV': round(av_bv, 2),
        'A_V_grid': av_best,
        'A_V_adopted': av_adopted,
        'E_BP_RP': round(ebr, 4),
        'A_G': round(ag, 4),
        'M_G_raw': round(mg_raw, 3),
        'M_G_corrected': round(mg_corr, 3),
        'M_V': round(mv, 2),
        'BC_V': bc_v,
        'M_bol': round(mbol, 2),
        'L_Lsun': round(L_sol, 1),
        'dist_pc': DIST_PC,
        'DM': round(DM, 3),
        'M1_estimated': m1_est,
        'M1_sigma': m1_sigma,
        'chi2_red_dered': round(chi2_dered, 2),
    }
    outpath = os.path.join(basedir, '..', 'results', 'sed_fit_results.json')
    with open(outpath, 'w') as f:
        json.dump(results, f, indent=2)
    print(f'\n  ✓ Saved: {outpath}')

    # Figure
    figpath = os.path.join(basedir, '..', 'paper', 'figures',
                           'fig_sed_extinction.pdf')
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    lam = [FILTERS[b]['lam'] for b in bands]

    axes[0].errorbar(lam, obs_dered, yerr=[e for e in obs_err],
                     fmt='o', color='darkred', label='Observed (dereddened)',
                     zorder=5)
    axes[0].plot(lam, model_dered, 's', color='steelblue', ms=8,
                 label=f'BB T={teff_best}K, A$_V$={av_best:.1f}')
    axes[0].set_xscale('log')
    axes[0].set_yscale('log')
    axes[0].set_xlabel('Wavelength (μm)')
    axes[0].set_ylabel('Flux (Jy)')
    axes[0].set_title(f'SED fit (χ²_red = {chi2_dered:.2f})')
    axes[0].legend(fontsize=8)

    axes[1].bar(range(len(bands)), res, color='steelblue', alpha=0.7)
    axes[1].axhline(0, color='k', lw=0.5)
    axes[1].set_xticks(range(len(bands)))
    axes[1].set_xticklabels(bands, rotation=45)
    axes[1].set_ylabel('Residual (σ)')
    axes[1].set_title('Residuals')

    fig.suptitle(f'HD 335406 — SED and Extinction Analysis\n'
                 f'SpT: G5 III (inferred), A$_V$ = {av_adopted:.2f}, '
                 f'T$_{{eff}}$ = {teff_spt} K',
                 fontsize=12, fontweight='bold')
    plt.tight_layout()
    fig.savefig(figpath, dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f'  ✓ Figure saved: {figpath}')


if __name__ == '__main__':
    main()
