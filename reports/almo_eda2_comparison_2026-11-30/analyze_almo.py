"""Compare ALMO-EDA2 (GPU4PySCF) with GKS-EDA (ours and published) term by term, and timing.

Term mapping (kcal/mol):
  electrostatics : ALMO classical electrostatic (frozen monomer densities)  vs  GKS electrostatic
  frozen         : ALMO frozen (classical-free ele + Pauli + dispersion)     vs  GKS ele + Pauli + corr/disp
  orbital        : ALMO polarization + charge transfer                       vs  GKS polarization
  total          : ALMO total (own-basis fragments, no counterpoise)         vs  GKS total (counterpoise)
Usage (repo root): python reports/almo_eda2_comparison_2026-11-30/analyze_almo.py [OUT.json]
"""
import json, sys
from pathlib import Path
import numpy as np

D = Path('reports/almo_eda2_comparison_2026-11-30')
res = json.loads((D/'almo_results.json').read_text())


def mapped(a):
    return dict(ele=a['classical_electrostatic'], frozen=a['frozen'], orbital=a['polarization'] + a['charge_transfer'], int=a['total'])


def gks_mapped(g):
    return dict(ele=g['ele'], frozen=g['ele'] + g['pauli'] + g['corrdisp'], orbital=g['pol'], int=g['int'])


rows = []
for name, r in res.items():
    a, g, p = mapped(r['almo_kcal']), gks_mapped(r['gks_kcal']), gks_mapped(r['ref_kcal'])
    closure = r['almo_kcal']['frozen'] + r['almo_kcal']['polarization'] + r['almo_kcal']['charge_transfer'] - r['almo_kcal']['total']
    rows.append(dict(name=name, set=r['set'], nbas=r['nbas'], almo=a, gks=g, ref=p, closure=closure,
                     ct=r['almo_kcal']['charge_transfer'], disp=r['almo_kcal']['dispersion'],
                     almo_s=r['almo_seconds'], gks_s=r['gks_seconds']))

stats = {}
for k in ('ele', 'frozen', 'orbital', 'int'):
    for vs in ('ref', 'gks'):
        d = np.array([x['almo'][k] - x[vs][k] for x in rows])
        a = np.array([x['almo'][k] for x in rows]); b = np.array([x[vs][k] for x in rows])
        stats[f'{k}_vs_{vs}'] = dict(mad=float(np.mean(abs(d))), mean_signed=float(np.mean(d)), max_abs=float(np.max(abs(d))),
                                    r=float(np.corrcoef(a, b)[0, 1]) if len(rows) > 2 else None)
ratio = np.array([x['almo_s'] / x['gks_s'] for x in rows])
stats['timing'] = dict(almo_median_s=float(np.median([x['almo_s'] for x in rows])), gks_median_s=float(np.median([x['gks_s'] for x in rows])),
                       ratio_median=float(np.median(ratio)), ratio_min=float(ratio.min()), ratio_max=float(ratio.max()))
stats['max_abs_closure_kcal'] = float(max(abs(x['closure']) for x in rows))
stats['n'] = len(rows)

print(f"n = {len(rows)}; ALMO closure max {stats['max_abs_closure_kcal']:.1e} kcal/mol")
print(f"{'term':8s} {'vs':4s} {'MAD':>6s} {'mean':>7s} {'max':>6s} {'r':>6s}")
for k, v in stats.items():
    if '_vs_' in k:
        t, vs = k.split('_vs_'); print(f"{t:8s} {vs:4s} {v['mad']:6.2f} {v['mean_signed']:7.2f} {v['max_abs']:6.2f} {v['r'] if v['r'] is None else round(v['r'], 3)!s:>6s}")
print('timing', {k: round(v, 2) for k, v in stats['timing'].items()})
print(f"\n{'case':22s} {'ele A/G/ref':>20s} {'orbital A/G':>14s} {'CT':>6s} {'int A/G':>14s} {'t A/G (s)':>12s}")
for x in rows:
    print(f"{x['name']:22s} {x['almo']['ele']:6.2f}/{x['gks']['ele']:6.2f}/{x['ref']['ele']:6.2f} {x['almo']['orbital']:6.2f}/{x['gks']['orbital']:6.2f} "
          f"{x['ct']:6.2f} {x['almo']['int']:6.2f}/{x['gks']['int']:6.2f} {x['almo_s']:5.0f}/{x['gks_s']:5.0f}")
if len(sys.argv) > 1:
    Path(sys.argv[1]).write_text(json.dumps(dict(stats=stats, rows=rows), indent=1))
