#!/usr/bin/env python
"""Seeds for the external GKS-EDA(sol) check against Shen, Su & Wu 2018 (PCCP, doi 10.1039/C8CP05358H).

Halogen-bond complexes Y...X-X' (donors BrF, ClF, Br2, Cl2; acceptors pyridine, NH3, H2S, Me2O, H2O, HCN). I2 is
excluded: the EDA code supports all-electron bases only and the paper uses aug-cc-pVDZ-PP on I. Acceptors: RDKit
ETKDG + MMFF94; donors: diatomics at approximate M06-2X bond lengths. X-X' is placed on the acceptor lone-pair
axis (sp/sp2: away from the neighbour centroid; sp3 O/S: tetrahedral lone pair) at the paper's gas-phase R (ESI
Table S2), linear Y-X-X'. Seeds only; every complex is re-optimized. Also writes the ESI reference tables
(S2 R gas/water, S3 gas EDA, S11 water EDA, M06-2X/ACCD) from the SI text to examples/xb/shen2018_m062x.csv.
Usage: build_xb_complexes.py <SI text from pdftotext -layout>"""
import csv, json, re, sys
from pathlib import Path
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

OUT = Path('examples/xb')
DONORS = {'BrF': ('Br', 'F', 1.76), 'ClF': ('Cl', 'F', 1.63), 'Br2': ('Br', 'Br', 2.28), 'Cl2': ('Cl', 'Cl', 1.99)}
ACCEPTORS = {'pyridine': ('c1ccncc1', 'N', 'sp2'), 'NH3': ('N', 'N', 'sp3n'), 'H2S': ('S', 'S', 'sp3'),
             'Me2O': ('COC', 'O', 'sp3'), 'H2O': ('O', 'O', 'sp3'), 'HCN': ('C#N', 'N', 'sp')}


def acceptor(smiles):
    m = Chem.AddHs(Chem.MolFromSmiles(smiles)); AllChem.EmbedMolecule(m, randomSeed=7); AllChem.MMFFOptimizeMolecule(m)
    return m, m.GetConformer().GetPositions()


def lone_pair(m, X, y, kind):
    nb = [a.GetIdx() for a in m.GetAtomWithIdx(y).GetNeighbors()]
    v = X[y] - X[nb].mean(0); v /= np.linalg.norm(v)
    if kind != 'sp3': return v  # sp, sp2, NH3: along the neighbour-centroid axis
    n = np.cross(X[nb[0]] - X[y], X[nb[1]] - X[y]); n /= np.linalg.norm(n)
    d = np.cos(np.radians(54.75)) * v + np.sin(np.radians(54.75)) * n  # tetrahedral lone pair
    return d / np.linalg.norm(d)


def si_tables(text):
    L = text.splitlines(); rows = {}
    def block(title):
        i = next(k for k, l in enumerate(L) if l.strip().startswith(title)); out = []
        for l in L[i + 1:]:
            if l.strip().startswith('Table S'): break
            t = l.split()
            if len(t) >= 6 and t[0] in ('BrF', 'ClF', 'I2', 'Br2', 'Cl2'):
                acc = t[1] if t[1] != 'H2' else 'H2O'; vals = [float(x) for x in t[2:] if re.fullmatch(r'-?\d+\.\d+', x)]
                out.append((t[0], acc, vals))
        return out
    for d, a, v in block('Table S2.'): rows.setdefault((d, a), {}).update(R_gas=v[0], angle_gas=v[1], R_water=v[8], angle_water=v[9])
    for d, a, v in block('Table S3.'): rows[(d, a)].update(dict(zip(['gas_ele', 'gas_pauli', 'gas_pol', 'gas_corrdisp', 'gas_int'], v)))
    for d, a, v in block('Table S11.'): rows[(d, a)].update(dict(zip(['water_ele', 'water_pauli', 'water_pol', 'water_desol', 'water_corrdisp', 'water_int'], v)))
    return rows


def main():
    rows = si_tables(Path(sys.argv[1]).read_text()); assert len(rows) == 30, len(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    keys = ['R_gas', 'angle_gas', 'R_water', 'angle_water', 'gas_ele', 'gas_pauli', 'gas_pol', 'gas_corrdisp', 'gas_int',
            'water_ele', 'water_pauli', 'water_pol', 'water_desol', 'water_corrdisp', 'water_int']
    with open(OUT / 'shen2018_m062x.csv', 'w', newline='') as f:
        f.write('# Shen, Su, Wu 2018 PCCP (doi 10.1039/C8CP05358H) ESI, M06-2X/aug-cc-pVDZ(-PP), counterpoise GKS-EDA; CPCM/UFF x1.1.\n'
                '# Table S2 (R in A, Y-X-X\' angle in deg), S3 (gas, kcal/mol), S11 (water eps 78.36, kcal/mol). Pauli = exchange + repulsion.\n')
        w = csv.writer(f); w.writerow(['donor', 'acceptor'] + keys)
        for (d, a), v in rows.items(): w.writerow([d, a] + [v[k] for k in keys])
    for (dn, an), v in rows.items():
        if dn == 'I2': continue
        smi, ysym, kind = ACCEPTORS[an]; m, X = acceptor(smi)
        y = next(a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == ysym)
        d = lone_pair(m, X, y, kind); xs, xps, bl = DONORS[dn]
        sym = [a.GetSymbol() for a in m.GetAtoms()] + [xs, xps]
        coords = np.vstack([X, X[y] + v['R_gas'] * d, X[y] + (v['R_gas'] + bl) * d])
        na = len(X); bonds = [[b.GetBeginAtomIdx(), b.GetEndAtomIdx(), float(b.GetBondTypeAsDouble())] for b in m.GetBonds()] + [[na, na + 1, 1.0]]
        meta = dict(identity=f'{an}...{dn} halogen-bond complex (Shen 2018 set)', protonation='neutral closed-shell monomers',
                    charge=0, spin=0, bonds=bonds,
                    fragments=[dict(name=an, atoms=list(range(na)), charge=0, spin=0), dict(name=dn, atoms=[na, na + 1], charge=0, spin=0)],
                    xb_atoms=dict(acceptor=y, halogen=na, outer=na + 1),
                    geometry_provenance=f'RDKit ETKDG/MMFF94 acceptor; {dn} at {bl} A; Y...X = ESI Table S2 gas R {v["R_gas"]} A on the lone-pair axis; not quantum-optimized')
        stem = OUT / f'xb_{dn}_{an}'
        stem.with_suffix('.xyz').write_text(f'{len(sym)}\nseed {an}...{dn}\n' + ''.join(f'{s} {r[0]:.8f} {r[1]:.8f} {r[2]:.8f}\n' for s, r in zip(sym, coords)))
        stem.with_suffix('.json').write_text(json.dumps(meta, indent=1) + '\n')
    print(len(list(OUT.glob('xb_*.xyz'))), 'seeds')


if __name__ == '__main__':
    main()
