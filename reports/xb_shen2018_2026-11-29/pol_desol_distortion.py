"""Test: does XEDA's desolvation include solute electronic distortion?

Hypothesis (from Tang et al., JCC 42, 2341, 2021, Sec. 3: desol uses GAMESS solvation free energies "in different
steps"): GAMESS solvation free energy = G_sol - E_gas(gas SCF), so it contains dist = E_gas[rho_sol] - E_gas[rho_gas]
at fixed geometry. Then desol_XEDA = desol_ours + dist(S) - dist(A) - dist(B), pol_XEDA = pol_ours - (same).

E_gas[rho_sol] is the archived `energy_hartree` of each reference state (gas functional at the SCRF density).
This script runs only the gas-phase SCFs at the water geometries (complex; fragments with ghost atoms, complex basis),
seeded from the archived SCRF densities. Resumable: finished cases are kept in the output JSON.

Usage (from repo root): python reports/xb_shen2018_2026-11-29/pol_desol_distortion.py OUT.json
"""
import json, sys
from dataclasses import replace
from pathlib import Path
import numpy as np
sys.path.insert(0, 'src')
from eda_gpu.engine import Settings
from eda_gpu.gks import Algebra, reference_state

H = 627.509474
RUN = Path('runs/xb_shen2018_water_m062x_accd')
out_path = Path(sys.argv[1])
cmp = {x['name']: x for x in json.load(open('reports/xb_shen2018_2026-11-29/comparison.json'))['water']['cases']}
out = json.loads(out_path.read_text()) if out_path.exists() else {}
for d in sorted(RUN.glob('xb_*')):
    if d.name not in cmp or not (d/'eda/result.json').exists() or d.name in out:
        continue
    r = json.loads((d/'eda/result.json').read_text())
    s = Settings(**{k: v for k, v in r['settings'].items() if k in Settings.__dataclass_fields__})
    s = replace(s, solvent='none', backend='gpu', gpu_temperature_limit=80.0, cpu_temperature_limit=85.0)
    algebra = Algebra(s.backend)
    L = (d/'optimization/optimized.xyz').read_text().split('\n'); n = int(L[0])
    symbols = [t.split()[0] for t in L[2:2+n]]
    coords = [tuple(map(float, t.split()[1:4])) for t in L[2:2+n]]
    z = np.load(d/'eda/reference_densities.npz')
    rs = r['reference_states']
    states = [('S', symbols, dict(charge=0, spin=0), z['complex_density'], rs['complex'])]
    for i, f in enumerate(rs['fragments']):
        lab = [x if k in f['atoms'] else 'ghost-'+x for k, x in enumerate(symbols)]
        states.append(('AB'[i], lab, dict(charge=f['charge'], spin=f['spin']), z[f'fragment_{i}_density'], f))
    o = {}
    for key, lab, meta, dm, ref in states:
        st = reference_state(lab, coords, meta, s, algebra, label=f'{d.name} {key} gas SCF', initial_density=dm)
        e_gas = st[3]['energy_hartree']
        o[key] = dict(e_gas_at_gas_density=e_gas, e_gas_at_sol_density=ref['energy_hartree'],
                      distortion_kcal=(ref['energy_hartree']-e_gas)*H)
    dist = o['S']['distortion_kcal'] - o['A']['distortion_kcal'] - o['B']['distortion_kcal']
    c = cmp[d.name]
    o.update(delta_distortion_kcal=dist,
             desol_ours=c['ours']['desol'], desol_ref=c['ref']['desol'], desol_corrected=c['ours']['desol']+dist,
             pol_ours=c['ours']['pol'], pol_ref=c['ref']['pol'], pol_corrected=c['ours']['pol']-dist)
    out[d.name] = o
    out_path.write_text(json.dumps(out, indent=1))
    print(d.name, {k: round(o[k], 2) for k in ('delta_distortion_kcal', 'desol_ours', 'desol_corrected', 'desol_ref')}, flush=True)

names = sorted(out)
for k in ('desol', 'pol'):
    ref = np.array([out[x][f'{k}_ref'] for x in names])
    for v in ('ours', 'corrected'):
        a = np.array([out[x][f'{k}_{v}'] for x in names])
        print(f'{k:5s} {v:9s} MAD {np.mean(abs(a-ref)):.2f} max {np.max(abs(a-ref)):.2f} '
              f'slope {np.polyfit(a, ref, 1)[0]:.2f} r {np.corrcoef(a, ref)[0, 1]:.3f}')
