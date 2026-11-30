"""Diagnose the pol/desol partition difference vs Shen 2018 (ESI Table S11) from archived densities, no SCF.

Our GKS-EDA(sol) puts the whole solvation change S - sum(M) into desolvation, and evaluates polarization with the
gas-phase functional only:
    pol_ours   = E_gas[D_S] - E_gas[D_ASN]
    desol_ours = E_solv[D_S] - sum E_solv[D_M]
Hypothesis (EDA-PCM style): the reference charges the solvation change caused by orbital relaxation (ASN -> S) to
polarization, so
    pol_alt    = pol_ours + (E_solv[D_S] - E_solv[D_ASN])
    desol_alt  = E_solv[D_ASN] - sum E_solv[D_M]
E_solv[D] = 0.5 q.V for density D in the complex cavity (C-PCM, same settings as the run), evaluated on CPU from
reference_densities.npz. Also reports the variant with the non-orthogonalised direct-product density D_A + D_B.
Checks: E_solv of the stored complex and fragment densities must reproduce the archived solvation energies.
Usage (repo root): .env/bin/python reports/xb_shen2018_2026-11-29/pol_desol_split.py
"""
import json, sys
from pathlib import Path
import numpy as np
from pyscf import gto, dft, lib
sys.path.insert(0, 'src')
from eda_gpu.engine import Settings
from eda_gpu.solvent import attach, surface_nuclear_potential

lib.num_threads(8)
H = 627.509474
RUN = Path('runs/xb_shen2018_water_m062x_accd')
OUT = Path(__file__).with_name('pol_desol_split.json')


def esolv(mf, dm, vnuc):
    pcm = mf.with_solvent
    pcm.v_grids_n = vnuc
    return float(pcm._get_vind(dm)[0])


rows = {}
for d in sorted(RUN.glob('xb_*')):
    rj = d / 'eda' / 'result.json'
    if not rj.exists():
        continue
    r = json.loads(rj.read_text())
    s = Settings(**{**{k: v for k, v in r['settings'].items() if k in Settings.__dataclass_fields__}, 'backend': 'cpu'})
    L = (d / 'optimization' / 'optimized.xyz').read_text().split('\n'); n = int(L[0])
    atoms = [(t.split()[0], tuple(map(float, t.split()[1:4]))) for t in L[2:2 + n]]
    frs = r['reference_states']['fragments']
    mol = gto.M(atom=atoms, unit='Angstrom', charge=sum(f['charge'] for f in frs), spin=0, basis=s.basis, cart=s.cart, verbose=0)
    mf = attach(dft.RKS(mol, xc=s.xc), s)
    pcm = mf.with_solvent
    vall = np.array(pcm.v_grids_n)
    vfr = []
    for f in frs:
        q = np.zeros(mol.natm); q[f['atoms']] = mol.atom_charges()[f['atoms']]
        vfr.append(surface_nuclear_potential(mol, pcm.surface, q))
    z = np.load(d / 'eda' / 'reference_densities.npz')
    eS = esolv(mf, z['complex_density'], vall)
    eM = [esolv(mf, z[f'fragment_{i}_density'], vfr[i]) for i in range(2)]
    eASN = esolv(mf, z['asn_density'], vall)
    eDP = esolv(mf, z['fragment_0_density'] + z['fragment_1_density'], vall)
    c = {k: v * H for k, v in r['components_hartree'].items()}
    chk = dict(complex=abs(eS - r['reference_states']['complex']['solvation_hartree']),
               fragments=max(abs(eM[i] - frs[i]['solvation_hartree']) for i in range(2)))
    shift = (eS - eASN) * H
    rows[d.name] = dict(check_hartree=chk, pol_ours=c['polarization'], desol_ours=c['desolvation'],
                        relax_solv_S_minus_ASN=shift, pol_alt=c['polarization'] + shift, desol_alt=(eASN - sum(eM)) * H,
                        desol_dp=(eDP - sum(eM)) * H, pol_dp=c['polarization'] + (eS - eDP) * H)
    print(d.name, {k: (round(v, 3) if isinstance(v, float) else {a: f'{b:.1e}' for a, b in v.items()}) for k, v in rows[d.name].items()}, flush=True)
OUT.write_text(json.dumps(rows, indent=1) + '\n')
