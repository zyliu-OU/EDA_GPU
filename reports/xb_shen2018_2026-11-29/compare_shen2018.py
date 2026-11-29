"""Compare our GKS-EDA(sol) (M06-2X/aug-cc-pVDZ, re-optimized geometries) with Shen, Su & Wu 2018 ESI Tables S2/S3/S11.
Pauli = exchange + repulsion; corr+disp = generalized_correlation + explicit_dispersion. Writes comparison.json, prints tables."""
import csv, json
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr
HERE = Path(__file__).parent
REF = {(r['donor'], r['acceptor']): {k: float(v) for k, v in r.items() if k not in ('donor', 'acceptor')}
       for r in csv.DictReader(l for l in open('examples/xb/shen2018_m062x.csv') if not l.startswith('#'))}
RUNS = {'gas': Path('runs/xb_shen2018_gas_m062x_accd'), 'water': Path('runs/xb_shen2018_water_m062x_accd')}
COMP = {'gas': ['ele', 'pauli', 'pol', 'corrdisp', 'int'], 'water': ['ele', 'pauli', 'pol', 'desol', 'corrdisp', 'int']}


def ours(c):
    k = c['components_kcal_mol']
    return dict(ele=k['electrostatic'], pauli=k['exchange'] + k['repulsion'], pol=k['polarization'], desol=k.get('desolvation', 0.0),
                corrdisp=k['generalized_correlation'] + k.get('explicit_dispersion', 0.0), int=k['total'])


def geom(run, name):
    seed = json.loads(Path(f'examples/xb/{name}.json').read_text())['xb_atoms']
    L = (run / name / 'optimization' / 'optimized.xyz').read_text().splitlines()[2:]
    X = np.array([[float(v) for v in l.split()[1:4]] for l in L if l.strip()])
    y, x, o = X[seed['acceptor']], X[seed['halogen']], X[seed['outer']]
    a = np.degrees(np.arccos(np.dot(y - x, o - x) / np.linalg.norm(y - x) / np.linalg.norm(o - x)))
    return float(np.linalg.norm(y - x)), float(a)


out = {}
for env, run in RUNS.items():
    if not (run / 'summary.json').exists(): continue
    cases = json.loads((run / 'summary.json').read_text())['cases']; rows = []
    for name, c in sorted(cases.items()):
        _, dn, an = name.split('_', 2)
        if c.get('eda') != 'success':
            st = c.get('error') or (f"eda {c['eda']}" if 'eda' in c else f"optimization {c.get('optimization', 'missing')}, EDA not run yet")
            rows.append(dict(name=name, status=str(st)[:120])); continue
        R, ang = geom(run, name); ref = REF[(dn, an)]
        rows.append(dict(name=name, donor=dn, acceptor=an, R=R, angle=ang, R_ref=ref[f'R_{env}'], closure=c['closure_residual_hartree'],
                         topology=c.get('bonding_topology_preserved'), ours=ours(c), ref={k: ref[f'{env}_{k}'] for k in COMP[env]}))
    ok = [r for r in rows if 'ours' in r]; stats = {}
    if len(ok) < 3: print(f'{env}: only {len(ok)} cases, skipped'); continue
    for k in COMP[env]:
        a = np.array([r['ours'][k] for r in ok]); b = np.array([r['ref'][k] for r in ok]); d = a - b
        stats[k] = dict(n=len(ok), mad=float(np.abs(d).mean()), mean_signed=float(d.mean()), max_abs=float(np.abs(d).max()),
                        r=float(np.corrcoef(a, b)[0, 1]), slope=float(np.polyfit(b, a, 1)[0]), spearman=float(spearmanr(a, b)[0]),
                        mean_ref_abs=float(np.abs(b).mean()))
    dR = np.array([r['R'] - r['R_ref'] for r in ok])
    stats['R'] = dict(mad=float(np.abs(dR).mean()), mean_signed=float(dR.mean()), max_abs=float(np.abs(dR).max()))
    out[env] = dict(cases=rows, stats=stats, not_done=[r for r in rows if 'ours' not in r])
    print(f'\n## {env}: {len(ok)}/{len(rows)} cases with EDA; R vs ESI S2: MAD {stats["R"]["mad"]:.3f} A, mean {stats["R"]["mean_signed"]:+.3f}, max {stats["R"]["max_abs"]:.3f}')
    print('| component | MAD | mean signed | max abs | r | slope | Spearman | mean abs (ref) |')
    print('| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |')
    for k in COMP[env]:
        s = stats[k]; print(f"| {k} | {s['mad']:.2f} | {s['mean_signed']:+.2f} | {s['max_abs']:.2f} | {s['r']:.3f} | {s['slope']:.2f} | {s['spearman']:.2f} | {s['mean_ref_abs']:.2f} |")
    print('| complex | R ours/ref | ' + ' | '.join(f'{k} ours/ref' for k in COMP[env]) + ' |')
    for r in ok:
        print(f"| {r['acceptor']}...{r['donor']} | {r['R']:.3f}/{r['R_ref']:.3f} | " + ' | '.join(f"{r['ours'][k]:.2f}/{r['ref'][k]:.2f}" for k in COMP[env]) + ' |')
    for r in out[env]['not_done']: print('NOT DONE', r)
(HERE / 'comparison.json').write_text(json.dumps(out, indent=1) + '\n')
