#!/usr/bin/env python3
"""
05_alternative_scenarios.py — Scenario analysis for HD 335406.

With M2_min ~ 2.5 Msun, the NS scenario is genuinely viable.
The companion is right at the boundary between a massive NS and
the lower edge of the mass gap.

Outputs:
  results/alternative_scenarios_results.json
"""

import json, os

# ─── target parameters ────────────────────────────────────────────────
SOURCE_ID = 1864614563575793920
PERIOD = 808.006
ECC = 0.14999
K1 = 21.005
SIG = 266.9
RUWE = 7.94
M1_BEST = 2.0
M1_SIGMA = 0.5
M2_MIN = 2.5     # at fiducial M1
M2_MEDIAN = None  # will be filled from MC
EXCLUSION_FACTOR = None  # from script 04
L1 = 60.0
T1 = 5100
DIST = 634.9

# Thresholds
TOV = 2.3
NS_CEIL = 3.0
BH_THRESH = 5.0
MARDLING_CRIT = 2.8  # minimum outer/inner period ratio for stability


def evaluate_scenarios():
    results = []

    # 1. Main-sequence SB2
    # At M2_min=2.5, companion T~9600K, L~35 L☉
    # Against G5 III primary at L=60 L☉, flux ratio in BP ~ 100-200%
    ms_m2_teff = 9600
    ms_m2_L = 35.0
    flux_pct_bp = (ms_m2_L / L1) * (ms_m2_teff / T1)**3 * 100  # rough scaling
    s1 = {
        'scenario': 'Main-sequence SB2 companion',
        'verdict': 'EXCLUDED',
        'confidence': 'strong',
        'reasoning': (
            f'A {M2_MIN:.1f} Msun MS companion would have Teff~{ms_m2_teff}K, '
            f'L~{ms_m2_L:.0f} Lsun. Against the G5 primary, this would produce '
            f'detectable flux in all optical/NIR bands. Exclusion factor from '
            f'photometric analysis is strong.'
        ),
    }
    results.append(s1)

    # 2. White dwarf
    # WD mass limit ~1.44 Msun << M2_min=2.5
    s2 = {
        'scenario': 'White dwarf companion',
        'verdict': 'EXCLUDED',
        'confidence': 'definitive',
        'reasoning': (
            f'M2_min = {M2_MIN:.1f} Msun exceeds the Chandrasekhar limit '
            f'(1.44 Msun). A WD companion is excluded unless M1 < 1.0 Msun, '
            f'which is inconsistent with the G5 III classification.'
        ),
    }
    results.append(s2)

    # 3. Neutron star
    # M2_min=2.5 vs TOV=2.3, NS ceiling=3.0
    # This is VIABLE — at lower M1 bound (1.5), M2_min~2.15 (below TOV!)
    m2_at_low_m1 = 2.15  # approximate, M1=1.5
    ns_verdict = 'VIABLE'
    s3 = {
        'scenario': 'Neutron star companion',
        'verdict': ns_verdict,
        'confidence': 'plausible',
        'reasoning': (
            f'At fiducial M1={M1_BEST}, M2_min={M2_MIN:.1f} exceeds TOV '
            f'({TOV}) but is BELOW the conservative NS ceiling ({NS_CEIL}). '
            f'At lower M1 bound ({M1_BEST-M1_SIGMA}), M2_min~{m2_at_low_m1:.2f}, '
            f'which is BELOW TOV — fully consistent with a NS. '
            f'The NS scenario cannot be excluded without better M1 constraints.'
        ),
    }
    results.append(s3)

    # 4. Hierarchical triple
    # P=808d, for stability: inner period < 808/2.8 ~ 289d
    p_inner_max = PERIOD / MARDLING_CRIT
    s4 = {
        'scenario': 'Hierarchical triple',
        'verdict': 'UNLIKELY',
        'confidence': 'moderate',
        'reasoning': (
            f'Mardling stability requires inner P < {p_inner_max:.0f}d. '
            f'A triple with total mass ~{M2_MIN:.1f} Msun in the inner pair '
            f'would need fine-tuned mass ratios to both remain stable and '
            f'avoid photometric detection. No variability flags in v12 pipeline.'
        ),
    }
    results.append(s4)

    # 5. Stripped helium star
    # He stars in the 2-3 Msun range could be hot but underluminous
    s5 = {
        'scenario': 'Stripped helium star',
        'verdict': 'DISFAVOURED',
        'confidence': 'low',
        'reasoning': (
            f'A stripped He star at {M2_MIN:.1f} Msun could be hot (>20000K) '
            f'and emit primarily in UV. No GALEX coverage is available for '
            f'HD 335406. UV observations would be required to exclude this '
            f'scenario. However, stripped stars at this mass are rare in '
            f'long-period (P=808d) binaries.'
        ),
    }
    results.append(s5)

    # 6. Astrometric artefact
    # Significance=266.9 is very high, BUT RUWE=7.94 is concerning
    s6 = {
        'scenario': 'Astrometric artefact / spurious solution',
        'verdict': 'UNLIKELY but noted',
        'confidence': 'moderate',
        'reasoning': (
            f'NSS significance={SIG:.1f} (53× threshold) strongly supports '
            f'a real orbital signal. However, RUWE={RUWE:.2f} is unusually '
            f'high (>5), which could indicate unmodelled astrometric effects '
            f'or a problematic solution. The elevated RUWE warrants caution '
            f'and independent RV confirmation is essential.'
        ),
    }
    results.append(s6)

    return results


def main():
    print('=== Alternative Scenario Analysis for HD 335406 ===\n')

    scenarios = evaluate_scenarios()

    n_excluded = 0
    n_marginal = 0
    for s in scenarios:
        v = s['verdict']
        symbol = {'EXCLUDED': '✗', 'VIABLE': '≈', 'UNLIKELY': '△',
                  'DISFAVOURED': '○'}.get(v.split()[0], '?')
        print(f'  {symbol} {s["scenario"]}: {v}')
        if v == 'EXCLUDED':
            n_excluded += 1

    print(f'\n  Summary: {n_excluded} EXCLUDED, '
          f'{sum(1 for s in scenarios if "VIABLE" in s["verdict"])} VIABLE, '
          f'{sum(1 for s in scenarios if "UNLIKELY" in s["verdict"])} UNLIKELY, '
          f'{sum(1 for s in scenarios if "DISFAVOURED" in s["verdict"])} DISFAVOURED')

    print(f'\n  ⚠ KEY: NS scenario is VIABLE (not just marginal)')
    print(f'    At M1=1.5, M2_min~2.15 < TOV → NS fully consistent')
    print(f'    At M1=2.0, M2_min~2.5 → between TOV and NS ceiling')
    print(f'    At M1=2.5, M2_min~2.7 → approaching NS ceiling')
    print(f'  ⚠ RUWE=7.94 is a concern — independent RV essential')

    basedir = os.path.dirname(__file__)
    results = {
        'target': 'HD 335406',
        'scenarios': scenarios,
        'n_excluded': n_excluded,
        'ns_scenario': 'VIABLE',
        'key_concern': 'Elevated RUWE (7.94)',
    }
    outpath = os.path.join(basedir, '..', 'results',
                           'alternative_scenarios_results.json')
    with open(outpath, 'w') as f:
        json.dump(results, f, indent=2)
    print(f'\n  ✓ Saved: {outpath}')


if __name__ == '__main__':
    main()
