"""ALMO-EDA2 (GPU4PySCF) vs GKS-EDA (EDA_GPU) on the two published GKS-EDA benchmark sets.

Cases: tryptamine-water neutral (Liu 2017 Table 3) and the 24 Shen 2018 gas-phase halogen bonds (ESI Table S3).
Same level as the published GKS-EDA values (M06-2X/aug-cc-pVDZ, direct integrals) at our archived optimized geometries.
ALMO-EDA2 here is closed-shell only and uses each fragment's own basis (no counterpoise), as in its definition.

Usage (repo root): python reports/almo_eda2_comparison_2026-11-30/run_almo.py OUT.json
Resumable: finished cases are kept in OUT.json. A simple temperature guard pauses between cases.
"""
import json, subprocess, sys, time
from pathlib import Path
from pyscf import gto
from eda_gpu.runtime import cpu_temperature
import ctypes
import gpu4pyscf.lib.cusolver as _cs
# Environment fix (diagnosed 2026-11-30): gpu4pyscf.lib.cusolver loads find_library('cusolver'), i.e. the system CUDA 13
# libcusolver.so.12, while CuPy uses the CUDA 12 wheel libcusolver.so.11 in .env; the mixed handle makes cusolverDnDsygvd
# return INTERNAL_ERROR for every matrix. Point that one ctypes binding at the .env library (same API, same argtypes).
_lib = ctypes.CDLL(str(Path(_cs.__file__).parents[2]/'nvidia/cusolver/lib/libcusolver.so.11'))
for _name in ('cusolverDnDsygvd_bufferSize', 'cusolverDnDsygvd', 'cusolverDnZhegvd_bufferSize', 'cusolverDnZhegvd'):
    _old, _new = getattr(_cs.libcusolver, _name), getattr(_lib, _name)
    _new.restype, _new.argtypes = _old.restype, _old.argtypes
_cs.libcusolver = _lib; _cs._buffersize.clear()
from gpu4pyscf.properties.eda import eval_ALMO_EDA_2_energies

KJ = 4.184  # kJ/mol per kcal/mol
GPU_MAX, GPU_RESUME, CPU_MAX, CPU_RESUME = 80.0, 65.0, 85.0, 75.0


def gpu_temperature():
    r = subprocess.run(['nvidia-smi', '--query-gpu=temperature.gpu', '--format=csv,noheader,nounits'],
                       capture_output=True, text=True, timeout=10)
    return float(r.stdout.split()[0])


def guard():
    g, c = gpu_temperature(), cpu_temperature() or 0.0
    if g < GPU_MAX and c < CPU_MAX:
        return 0.0
    start = time.time()
    while (gpu_temperature() > GPU_RESUME or (cpu_temperature() or 0.0) > CPU_RESUME) and time.time() - start < 900:
        time.sleep(15)
    return time.time() - start


def read_xyz(path):
    lines = Path(path).read_text().split('\n'); n = int(lines[0])
    return [(t.split()[0], tuple(map(float, t.split()[1:4]))) for t in lines[2:2+n]]


def cases():
    r = json.loads(Path('runs/tryptamine_neutral_gpu_direct_eda_v2/result.json').read_text())
    ref = json.loads(Path('references/tryptamine_water_2017.json').read_text())['cases']['A_H2O']
    c = r['components_hartree']; H = 627.509474
    yield dict(name='tryptamine_water', set='Liu 2017', atoms=read_xyz('runs/tryptamine_neutral_gpu_direct_eda_v2/initial.xyz'),
               frags=[f['atoms'] for f in r['reference_states']['fragments']],
               ref=dict(ele=ref['electrostatic'], pauli=ref['pauli'], pol=ref['polarization'], corrdisp=ref['generalized_correlation'], int=ref['total']),
               gks=dict(ele=c['electrostatic']*H, pauli=(c['exchange']+c['repulsion'])*H, pol=c['polarization']*H,
                        corrdisp=(c['generalized_correlation']+c['explicit_dispersion'])*H, int=r['counterpoise_interaction_energy_hartree']*H),
               gks_seconds=r['seconds'])
    cmp = json.loads(Path('reports/xb_shen2018_2026-11-29/comparison.json').read_text())['gas']['cases']
    for x in cmp:
        d = Path('runs/xb_shen2018_gas_m062x_accd')/x['name']
        r = json.loads((d/'eda/result.json').read_text())
        yield dict(name=x['name'], set='Shen 2018', atoms=read_xyz(d/'optimization/optimized.xyz'),
                   frags=[f['atoms'] for f in r['reference_states']['fragments']],
                   ref=x['ref'], gks={k: v for k, v in x['ours'].items() if k != 'desol'}, gks_seconds=r['seconds'])


out_path = Path(sys.argv[1]); out_path.parent.mkdir(parents=True, exist_ok=True)
out = json.loads(out_path.read_text()) if out_path.exists() else {}
for case in cases():
    if case['name'] in out:
        continue
    cooled = guard()
    mols = [gto.M(atom=[case['atoms'][i] for i in f], unit='Angstrom', basis='aug-cc-pvdz', charge=0, spin=0, cart=False, verbose=0)
            for f in case['frags']]
    t0 = time.time()
    try:
        eda, dft = eval_ALMO_EDA_2_energies(mols, xc='m06-2x', verbose=0)
    except Exception as ex:  # record and continue; failed cases are retried on the next launch
        print(case['name'], 'FAILED', type(ex).__name__, ex, flush=True)
        continue
    sec = time.time() - t0
    almo = {k.replace(' ', '_'): v / KJ for k, v in eda.items() if k != 'unit'}  # kcal/mol
    out[case['name']] = dict(set=case['set'], nbas=sum(m.nao for m in mols), almo_kcal=almo, almo_seconds=sec, cooldown_seconds=cooled,
                             gks_kcal=case['gks'], ref_kcal=case['ref'], gks_seconds=case['gks_seconds'])
    out_path.write_text(json.dumps(out, indent=1))
    print(case['name'], f"{sec:.1f}s", {k: round(v, 2) for k, v in almo.items()}, flush=True)
print('done', len(out))
