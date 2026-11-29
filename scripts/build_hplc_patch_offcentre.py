#!/usr/bin/env python
"""Off-centre base placements on the 3-chain C8 patch, plus the capped 2'-deoxythymidine residue (rdkit==2026.9.1).

Why: on the patch, 15/20 base placements put the base ring into the central hollow (r < 2.5 A, h < 8 A), and the
base order C < U < G < A came from those (reports/hplc_patch_bases_2026-11-20/). These seeds keep the base ring
centroid laterally outside the hollow, on or beside the chains, to test whether the order survives without it.

residue_T: 5'-O-methylphosphodiester, 3'-O-methyl 2'-deoxythymidine (PubChem isomeric SMILES of thymidine), built
with the same caps and the same conformer windows as residue_A/C/G/U in build_hplc_models.py (anti chi, delta
55-105, beta 140-220, gamma 30-90 deg, no phosphate O...H-N/O < 2.5 A). The same windows keep only the base and
the missing 2'-OH different from the RNA residues; free deoxynucleotides also sample C2'-endo, not modelled here.

Off-centre seeds (patch_residue_<B>_off_<k>): rigid-body placements as build_hplc_patch.dock (same RNG seed, clash
rules, C2-plane floor), but the base-ring heavy-atom centroid must lie at lateral distance >= --r-min from the patch
axis (the chains stand at 4.39 A, the hollow is r < 2.5 A) and 3-10 A above the C1 plane. Ranked by base-ring heavy
atom ... patch C pairs within 4.5 A (ties: clearance), so the base, not only the backbone, touches the chains; kept
placements' base centroids are >= 3 A apart. Seeds only. base_ring_centroid() and lateral_position() are also used
by screen_hplc_patch.py --off-centre.

--reagents (option 2, 2026-11-29): the same off-centre docking for ion-pair reagents (patch_<reagent>_off_<k>). The
anchor is the reagent N instead of the base-ring centroid (the hollow test of the retention fit and splay check uses
the N: r < 2.5 A, h < 8 A); contacts are reagent-C ... patch-C pairs within 4.5 A, as in build_hplc_patch.dock. Kept
placements' N are >= 3 A apart.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolTransforms as T
from eda_gpu.model import load, xyz_text
from build_hplc_bridged import random_rotation
from build_hplc_complexes import complex_metadata
from build_hplc_models import OUT, embed, write
from build_hplc_patch import CLASH, CONTACT, HH, SEED, patch

THYMIDINE = 'CC1=CN(C(=O)NC1=O)[C@H]2C[C@@H]([C@H](O2)CO)O'  # PubChem CID 5789
CAPPED_DT = 'CC1=CN(C(=O)NC1=O)[C@H]2C[C@@H]([C@H](O2)COP(=O)([O-])OC)OC'
DT_PATTERN = Chem.MolFromSmarts('[CH3]O[P](=O)([O-])O[CH2][CH]1O[CH]([n,N])[CH2][CH]1O[CH3]')
CHAIN_ATOMS = 26


def build_residue_t():
    mol = Chem.AddHs(Chem.MolFromSmiles(CAPPED_DT))
    ids, energies = embed(mol, 1000, 2026)
    m = mol.GetSubstructMatch(DT_PATTERN)
    c5, c4, o4, c1, nglyc, c3, o3 = m[6], m[7], m[8], m[9], m[10], m[12], m[13]
    ref = next(a.GetIdx() for a in mol.GetAtomWithIdx(nglyc).GetNeighbors() if a.GetIdx() != c1 and any(
        b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(a).GetSymbol() == 'O' for b in a.GetBonds()))
    terminal = [m[3], m[4]]
    polar_h = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == 'H' and a.GetNeighbors()[0].GetSymbol() in ('N', 'O')]
    ok = []
    for cid, e in zip(ids, energies):
        conf = mol.GetConformer(cid)
        chi, delta = T.GetDihedralDeg(conf, o4, c1, nglyc, ref), T.GetDihedralDeg(conf, c5, c4, c3, o3)
        beta, gamma = T.GetDihedralDeg(conf, m[2], m[5], c5, c4) % 360, T.GetDihedralDeg(conf, m[5], c5, c4, c3)
        xyz = conf.GetPositions()
        contact = min(float(np.linalg.norm(xyz[o] - xyz[h])) for o in terminal for h in polar_h)
        if (chi <= -120 or chi >= 150) and 55 <= delta <= 105 and 140 <= beta <= 220 and 30 <= gamma <= 90 and contact >= 2.5:
            ok.append((e, cid, chi, delta, beta, gamma, contact))
    if not ok: raise RuntimeError('residue_T: no anti/C3prime-endo-like conformer')
    e, cid, chi, delta, beta, gamma, contact = min(ok)
    write('residue_T', mol, cid, {
        'identity': 'capped DNA residue T: 5prime-O-methylphosphodiester, 3prime-O-methyl 2prime-deoxythymidine',
        'protonation': 'neutral canonical base; phosphodiester monoanion (-1); no added counterion',
        'stereochemistry': f'2-deoxy-beta-D-ribofuranosyl; CIP {Chem.FindMolChiralCenters(mol, useLegacyImplementation=False)}',
        'conformer_selection': {'criterion': 'as residue_A/C/G/U: lowest MMFF94 with anti chi, delta 55-105, beta 140-220, gamma 30-90 deg, '
                                             'no intramolecular phosphate O...H-N/O < 2.5 A',
                                'chi_deg': chi, 'delta_deg': delta, 'beta_deg': beta, 'gamma_deg': gamma,
                                'min_intramolecular_phosphate_O_polar_H_angstrom': contact, 'mmff94_kcal_mol': e,
                                'candidates': len(ok), 'embedded': len(ids)},
        'key_atoms': {'C5p': c5, 'C4p': c4, 'O4p': o4, 'C1p': c1, 'N_glycosidic': nglyc, 'C3p': c3, 'O3p': o3}})
    print(f'residue_T: chi {chi:.1f} delta {delta:.1f} beta {beta:.1f} gamma {gamma:.1f} from {len(ok)}/{len(ids)} conformers')


def base_ring_atoms(symbols, bonds, guest):
    """Heavy atoms of the base: everything reached from the glycosidic N without crossing to C1'."""
    nb = {i: set() for i in range(len(symbols))}
    for i, j, *_ in bonds: nb[i].add(j); nb[j].add(i)
    n, c1 = next((n, c) for n in guest if symbols[n] == 'N' for c in nb[n]
                 if symbols[c] == 'C' and any(symbols[o] == 'O' and sum(symbols[k] == 'C' for k in nb[o]) == 2 for o in nb[c]))
    base, stack = set(), [n]
    while stack:
        a = stack.pop()
        if a not in base: base.add(a); stack += [b for b in nb[a] if b != c1]
    return sorted(i for i in base if symbols[i] != 'H')


def lateral_position(coords, point, chains=3):
    """(height above the C1 plane, lateral distance from the patch axis) in the frame of check_base_hollow.py."""
    c1 = coords[[CHAIN_ATOMS * k for k in range(chains)]]; cen = c1.mean(0)
    nrm = np.cross(c1[1] - c1[0], c1[2] - c1[0]); nrm /= np.linalg.norm(nrm)
    if np.dot(coords[[CHAIN_ATOMS * k + 7 for k in range(chains)]].mean(0) - cen, nrm) < 0: nrm = -nrm
    v = point - cen; h = float(v @ nrm)
    return h, float(np.linalg.norm(v - h * nrm))


def base_ring_centroid(symbols, coords, meta):
    guest = meta['fragments'][1]['atoms']
    return coords[base_ring_atoms(symbols, meta['bonds'], guest)].mean(0)


def guest_anchor(symbols, coords, meta):
    """Base-ring centroid for residue guests, the (first) N for ion-pair reagents."""
    if meta.get('placement', {}).get('reagent', '').startswith('residue_'): return base_ring_centroid(symbols, coords, meta)
    return coords[next(i for i in meta['fragments'][1]['atoms'] if symbols[i] == 'N')]


def dock_offcentre(ps, pc, gs, gc, ring, trials, keep, rng, r_min, r_max, contact_atoms=None):
    contact_atoms = ring if contact_atoms is None else contact_atoms
    p_carbon = [i for i, s in enumerate(ps) if s == 'C']
    heavy_p, heavy_g = np.array([s != 'H' for s in ps]), np.array([s != 'H' for s in gs])
    floor = pc[[i for i in range(len(ps)) if i % CHAIN_ATOMS == 1], 2].max()
    centre = gc[ring].mean(axis=0)
    found = []
    for _ in range(trials):
        r = np.sqrt(rng.uniform(r_min ** 2, r_max ** 2)); phi = rng.uniform(0, 2 * np.pi); z = rng.uniform(3, 10)
        g = (gc - centre) @ random_rotation(rng).T + [r * np.cos(phi), r * np.sin(phi), z]
        if g[:, 2].min() < floor: continue
        d = np.linalg.norm(pc[:, None] - g[None], axis=2)
        if d[np.outer(heavy_p, heavy_g)].min() < CLASH or d[np.outer(~heavy_p, ~heavy_g)].min() < HH: continue
        contacts = int((d[np.ix_(p_carbon, contact_atoms)] < CONTACT).sum())
        found.append(((contacts, float(d[np.outer(heavy_p, heavy_g)].min())), g))
    kept = []
    for score, g in sorted(found, key=lambda t: t[0], reverse=True):
        c = g[ring].mean(axis=0)
        if all(np.linalg.norm(c - k[1][ring].mean(axis=0)) >= 3 for k in kept): kept.append((score, g))
        if len(kept) == keep: break
    return kept


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--bases', nargs='*', default=['A', 'C', 'G', 'U', 'T'])
    p.add_argument('--reagents', nargs='*', default=[], help='ion-pair reagents (examples/hplc/<name>.xyz), anchored on N')
    p.add_argument('--trials', type=int, default=50000)
    p.add_argument('--keep', type=int, default=8)
    p.add_argument('--r-min', type=float, default=4.5); p.add_argument('--r-max', type=float, default=9.0)
    p.add_argument('--output', default='examples/hplc/patch_bases_offcentre')
    a = p.parse_args()
    if 'T' in a.bases and not (OUT / 'residue_T.xyz').exists(): build_residue_t()
    ps, pc, pm = patch(3)
    out = Path(a.output); out.mkdir(parents=True, exist_ok=True)
    for b in a.bases:
        gs, gc, gm = load(OUT / f'residue_{b}.xyz', OUT / f'residue_{b}.json')
        gc = np.asarray(gc, float)
        ring = base_ring_atoms(gs, gm['bonds'], range(len(gs)))
        kept = dock_offcentre(ps, pc, gs, gc, ring, a.trials, a.keep, np.random.default_rng(SEED), a.r_min, a.r_max)
        if not kept: raise RuntimeError(f'residue_{b}: no acceptable off-centre placement')
        for n, ((contacts, clearance), g) in enumerate(kept):
            stem = out / f'patch_residue_{b}_off_{n}'
            coords = np.vstack([pc, g])
            h, r = lateral_position(coords, g[ring].mean(0))
            meta = complex_metadata(pm, gm, len(ps), f"{pm['identity']} + {gm['identity']}")
            meta['geometry_provenance'] = 'off-centre residue seed docked on the constructed patch; not optimized'
            meta['placement'] = {'reagent': f'residue_{b}', 'trials': a.trials, 'rng_seed': SEED, 'rank': n,
                                 'selection': f'base-ring centroid lateral r {a.r_min}-{a.r_max} A, h 3-10 A; most base-ring heavy atom...'
                                              f'patch-C pairs within {CONTACT} A; kept base centroids >= 3 A apart',
                                 'base_ring_patch_carbon_contacts': contacts, 'min_heavy_atom_distance_angstrom': clearance,
                                 'base_ring_height_angstrom': h, 'base_ring_lateral_angstrom': r}
            stem.with_suffix('.xyz').write_text(xyz_text(ps + gs, coords, f'{stem.name}; off-centre patch seed; angstrom'))
            stem.with_suffix('.json').write_text(json.dumps(meta, indent=2) + '\n')
            print(f'{stem}: {contacts} base-C contacts, clearance {clearance:.2f} A, base ring r {r:.2f} h {h:.2f} A')
    for reagent in a.reagents:
        gs, gc, gm = load(OUT / f'{reagent}.xyz', OUT / f'{reagent}.json')
        gc = np.asarray(gc, float)
        n_atom = [gs.index('N')]; carbons = [i for i, s in enumerate(gs) if s == 'C']
        kept = dock_offcentre(ps, pc, gs, gc, n_atom, a.trials, a.keep, np.random.default_rng(SEED), a.r_min, a.r_max, carbons)
        if not kept: raise RuntimeError(f'{reagent}: no acceptable off-centre placement')
        for n, ((contacts, clearance), g) in enumerate(kept):
            stem = out / f'patch_{reagent}_off_{n}'
            coords = np.vstack([pc, g])
            h, r = lateral_position(coords, g[n_atom[0]])
            meta = complex_metadata(pm, gm, len(ps), f"{pm['identity']} + {gm['identity']}")
            meta['geometry_provenance'] = 'off-centre reagent seed docked on the constructed patch; not optimized'
            meta['placement'] = {'reagent': reagent, 'trials': a.trials, 'rng_seed': SEED, 'rank': n,
                                 'selection': f'reagent N lateral r {a.r_min}-{a.r_max} A, h 3-10 A; most reagent-C...'
                                              f'patch-C pairs within {CONTACT} A; kept N >= 3 A apart',
                                 'reagent_carbon_contacts': contacts, 'min_heavy_atom_distance_angstrom': clearance,
                                 'reagent_N_height_angstrom': h, 'reagent_N_lateral_angstrom': r}
            stem.with_suffix('.xyz').write_text(xyz_text(ps + gs, coords, f'{stem.name}; off-centre patch seed; angstrom'))
            stem.with_suffix('.json').write_text(json.dumps(meta, indent=2) + '\n')
            print(f'{stem}: {contacts} C-C contacts, clearance {clearance:.2f} A, N r {r:.2f} h {h:.2f} A')


if __name__ == '__main__':
    main()
