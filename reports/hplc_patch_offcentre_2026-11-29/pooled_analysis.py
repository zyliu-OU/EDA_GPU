"""Per-base Boltzmann (298 K, optimized C-PCM energy) GKS-EDA(sol) descriptors for the centred, off-centre and pooled
placement sets on the 3-chain C8 patch (A/C/G/U RNA residues + dT), with hollow-insertion subsets, compared with
published orders: Maurer 2025 NTP times (C<U<G<A) and the Sturm 2007 80 C per-base increments (G -0.02, C 0, A +0.22,
T +0.36 min; reports/literature_comparison_2026-11-20). Writes pooled.json; prints markdown tables."""
import json, sys, itertools
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr
sys.path.insert(0, 'scripts')
from compare_base_retention import contacts
KT = 0.0019872041 * 298.15; H = 627.509474
D = Path('reports/hplc_patch_offcentre_2026-11-29')
CAMPS = {'centred': (Path('runs/hplc_patch_bases_cpcm_def2svp'), Path('examples/hplc/patch_bases'), D / 'hollow_centred.json'),
         'offcentre': (Path('runs/hplc_patch_bases_offcentre_cpcm_def2svp'), Path('examples/hplc/patch_bases_offcentre'), D / 'hollow_offcentre.json')}
MAURER = {'C': 1.50, 'U': 1.87, 'G': 1.99, 'A': 2.82}
STURM = {'G': -0.02, 'C': 0.0, 'A': 0.22, 'T': 0.36}
BASES = 'ACGTU'
pl = []  # one row per placement
for camp, (run, seeds, hol) in CAMPS.items():
    cases = json.loads((run / 'summary.json').read_text())['cases']
    npj = json.loads((run / 'nonpolar.json').read_text())['cases']; hv = json.loads(hol.read_text())
    for n, c in sorted(cases.items()):
        if c.get('eda') != 'success': continue
        sp = next(iter(next(v for k, v in npj.items() if k.endswith('/' + n))['splits'].values()))
        r = dict(name=n, campaign=camp, base=n.split('_')[2], E=c['optimized_energy_hartree'], inserted=hv[n]['inserted'],
                 base_r=hv[n]['base_r'], base_h=hv[n]['base_h'], eda_plus_cds=sp['eda_plus_cds_water'], buried_np=sp['buried_nonpolar_A2'],
                 **{k: c['components_kcal_mol'][k] for k in ['electrostatic', 'exchange', 'repulsion', 'polarization', 'generalized_correlation', 'desolvation', 'total']})
        r.update(contacts(seeds / f'{n}.json', run / n / 'optimization' / 'optimized.xyz'))
        pl.append(r)
DESC = ['total', 'eda_plus_cds', 'electrostatic', 'generalized_correlation', 'desolvation']

def agg(rows):
    E = np.array([r['E'] for r in rows]); w = np.exp(-(E - E.min()) * H / KT); w /= w.sum()
    o = {k: float(w @ np.array([r[k] for r in rows])) for k in DESC}
    b = rows[int(E.argmin())]; o.update({f'{k}/best': b[k] for k in DESC}); o['best'] = b['name']; o['n'] = len(rows)
    o['w_inserted'] = float(sum(wi for wi, r in zip(w, rows) if r['inserted'])); o['mean_total'] = float(np.mean([r['total'] for r in rows]))
    return o

SETS = {'centred': lambda r: r['campaign'] == 'centred', 'offcentre': lambda r: r['campaign'] == 'offcentre', 'pooled': lambda r: True,
        'pooled_inserted': lambda r: r['inserted'], 'pooled_flat': lambda r: not r['inserted']}

def rho(vals, ref):
    bs = [b for b in ref if b in vals]; x = np.array([vals[b] for b in bs]); t = np.array([ref[b] for b in bs])
    r = spearmanr(x, t)[0]; p = sum(spearmanr(x[list(q)], t)[0] <= r + 1e-12 for q in itertools.permutations(range(len(bs)))) / np.math.factorial(len(bs)) if hasattr(np, 'math') else None
    return float(r), p

def perm_p(x, t, r):
    qs = list(itertools.permutations(range(len(x)))); return sum(spearmanr(x[list(q)], t)[0] <= r + 1e-12 for q in qs) / len(qs)

out = dict(placements=pl, sets={})
rng = np.random.default_rng(0)
for s, f in SETS.items():
    rows = [r for r in pl if f(r)]; per = {b: agg([r for r in rows if r['base'] == b]) for b in BASES if any(r['base'] == b for r in rows)}
    res = dict(per_base=per, corr={})
    for k in ['total', 'total/best', 'eda_plus_cds', 'eda_plus_cds/best']:
        for lab, ref in (('maurer', MAURER), ('sturm', STURM)):
            bs = [b for b in ref if b in per]
            if len(bs) < len(ref): continue
            x = np.array([per[b][k] for b in bs]); t = np.array([ref[b] for b in bs]); r = float(spearmanr(x, t)[0])
            res['corr'][f'{k}|{lab}'] = dict(rho=r, p=perm_p(x, t, r), order_weak_to_strong=''.join(b for _, b in sorted(zip(x, bs), reverse=True)))
    # bootstrap of placements within each base, Boltzmann total: frequency of exact Maurer order and of T > A (Sturm)
    if s in ('centred', 'offcentre', 'pooled'):
        hits = dict(maurer_exact=0, T_gt_A=0, A_gt_C=0, A_gt_G=0, purines_gt_pyrimidines=0, T_gt_U=0); N = 2000
        byb = {b: [r for r in rows if r['base'] == b] for b in BASES}
        for _ in range(N):
            v = {b: agg([L[i] for i in rng.integers(0, len(L), len(L))])['total'] for b, L in byb.items()}
            hits['maurer_exact'] += v['A'] < v['G'] < v['U'] < v['C']; hits['T_gt_A'] += v['T'] < v['A']
            hits['A_gt_C'] += v['A'] < v['C']; hits['A_gt_G'] += v['A'] < v['G']; hits['T_gt_U'] += v['T'] < v['U']
            hits['purines_gt_pyrimidines'] += max(v['A'], v['G']) < min(v['C'], v['U'])
        res['bootstrap_boltzmann_total'] = {k: h / N for k, h in hits.items()}
    out['sets'][s] = res
(D / 'pooled.json').write_text(json.dumps(out, indent=1) + '\n')

for s, res in out['sets'].items():
    per = res['per_base']
    print(f'\n## {s}')
    print('| descriptor | ' + ' | '.join(per) + ' |'); print('| --- |' + ' ---: |' * len(per))
    for k in ['total', 'total/best', 'eda_plus_cds', 'electrostatic', 'generalized_correlation', 'desolvation']:
        print(f'| {k} | ' + ' | '.join(f'{per[b][k]:.2f}' for b in per) + ' |')
    print('| n | ' + ' | '.join(str(per[b]['n']) for b in per) + ' |')
    print('| Boltzmann weight on inserted | ' + ' | '.join(f"{per[b]['w_inserted']:.2f}" for b in per) + ' |')
    for k, c in res['corr'].items(): print(f"  {k:28s} rho {c['rho']:+.2f}  p {c['p']:.3f}  weak->strong {c['order_weak_to_strong']}")
    if 'bootstrap_boltzmann_total' in res: print('  bootstrap:', {k: round(v, 3) for k, v in res['bootstrap_boltzmann_total'].items()})
