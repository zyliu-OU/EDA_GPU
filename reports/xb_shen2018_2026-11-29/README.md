# External check of GKS-EDA(sol): Shen, Su & Wu 2018 halogen bonds (2026-11-29)

Reference: Shen, Su, Wu, *PCCP* **20**, 26126 (2018), doi 10.1039/C8CP05358H. ESI Tables S2 (geometry), S3 (gas) and S11
(water, ε 78.36), M06-2X/aug-cc-pVDZ GKS-EDA, transcribed in `examples/xb/shen2018_m062x.csv`.

**Protocol.** The ESI has no Cartesian coordinates, so 24 complexes (donors BrF/ClF/Br2/Cl2 × acceptors
pyridine/NH3/H2S/Me2O/H2O/HCN) were seeded with `scripts/build_xb_complexes.py` and re-optimized with our code. The
level of theory matches the paper: M06-2X/aug-cc-pVDZ, gas phase and C-PCM water with UFF radii ×1.1 (`--solvent-radii uff
--solvent-vdw-scale 1.1`). The I2 complexes were dropped because `eda` does not support ECPs yet. Queue:
`runs/queue_xb_shen2018.sh`; the run took ~2 h in total. Comparison: `python reports/xb_shen2018_2026-11-29/compare_shen2018.py`
→ `comparison.json`, `comparison.md` (full per-complex tables). Pauli = exchange + repulsion; corr+disp = generalized
correlation (no explicit dispersion in M06-2X).

**Gas, 24/24.** Every closure ≤ 1e-10 Eh. R(X···Y) agrees with Table S2 to MAD 0.004 Å (max 0.012 Å).

| component | MAD | mean signed | max abs | r | mean abs (ref) |
| --- | ---: | ---: | ---: | ---: | ---: |
| electrostatic | 0.17 | −0.05 | 0.63 | 1.000 | 17.1 |
| Pauli | 0.35 | +0.13 | 1.14 | 1.000 | 25.9 |
| polarization | 0.15 | +0.06 | 0.75 | 1.000 | 10.7 |
| corr+disp | 0.34 | −0.30 | 1.12 | 0.993 | 5.7 |
| total | 0.38 | −0.17 | 1.22 | 0.994 | 7.7 |

**Water, 23/24.** R agrees to MAD 0.003 Å. Cl2···pyridine was not analysed: in water it becomes a pyCl⁺···Cl⁻-like
complex, with N–Cl 1.776 Å here and 1.78 Å in the paper. Our topology check counts that as a new bond and skips the EDA.

| component | MAD | mean signed | max abs | r | mean abs (ref) |
| --- | ---: | ---: | ---: | ---: | ---: |
| electrostatic | 0.28 | −0.19 | 0.99 | 1.000 | 37.1 |
| Pauli | 0.40 | +0.17 | 1.30 | 1.000 | 63.7 |
| polarization | 2.14 | +2.14 | 8.40 | 1.000 | 28.5 |
| desolvation | 2.09 | −2.03 | 8.84 | 0.995 | 5.3 |
| pol + desol | 0.52 | +0.11 | 3.44 | — | — |
| corr+disp | 0.29 | −0.06 | 1.06 | 0.995 | 7.6 |
| total | 0.62 | +0.03 | 3.42 | 0.997 | 14.8 |

**Reading.**
- Gas phase: the decomposition reproduces the published one to ≤ 0.4 kcal/mol MAD per term. The largest deviations
  (~1 kcal/mol, corr+disp and total, Br2/BrF with NH3 or pyridine) are within what re-optimized geometries and grid
  differences plausibly give.
- Water: electrostatics, Pauli, corr+disp and the total agree as well as in the gas phase. Polarization and desolvation
  are split differently. Our polarization is less negative and our desolvation more negative, by up to 8–9 kcal/mol in
  the strongly charge-transfer complexes (NH3/pyridine with BrF/ClF/Br2/Cl2). The deviation grows with |pol|
  (corr −0.96), and the sum pol + desol agrees to 0.5 kcal/mol MAD. Both codes therefore assign the same total solvent
  response but draw the pol/desol boundary differently. The cause is not identified; candidates include how the
  reaction field of the polarized fragments is referenced, or GAMESS-specific C-PCM details such as tessellation and
  charge renormalization.
- The largest total deviation, NH3···BrF in water (−32.84 vs −29.42), comes from this pol/desol term.
- This is the first external check of the solvated decomposition. It supports the electrostatic, Pauli,
  correlation and total terms. The pol/desol split is not yet validated, so solvated results keep
  `scientifically_validated: false`.
