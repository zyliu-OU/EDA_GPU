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

## Pol/desol diagnosis (2026-11-30)
No new SCF was run for this diagnosis. Solvation energies were re-evaluated on CPU from each water run's archived
`reference_densities.npz`, using the same C-PCM settings and the complex cavity. The recomputed complex and fragment
solvation energies reproduce the archived values to ≤ 7e-15 Eh. Notation: Q(X) = ½ q·V, the PCM solvation free
energy of state X; S = complex; A, B = monomers in the complex cavity; ASN = orthonormalised frozen-monomer
(antisymmetrised) state; B(X,Y) = bilinear cross term of Q.

| Script → output | Test |
| --- | --- |
| `pol_desol_split.py` → `pol_desol_split.json` | Move the whole solvation change from orbital relaxation, Q(S) − Q(ASN), from desol into pol |
| `pol_desol_bilinear.py` → `pol_desol_bilinear.json` | Q and the cross terms B for S, ASN, A, B; least-squares search over 1–3-term combinations |
| `pol_desol_nuc_elec.py` → `pol_desol_nuc_elec.json` | Split each Q into nuclear and electronic parts (⟨Φ|v_SOL|Φ⟩ read as an electronic expectation value) |

Findings:
1. **The difference only moves energy between pol and desol.** pol + desol and the totals agree even where the pol gap
   is largest (Cl2···NH3: gap −8.4, total −0.03 kcal/mol). The gap is uncorrelated with the total deviation
   (r 0.09).
2. **The reference desolvation is about ⅔ of ours.** desol_ref ≈ 0.68 × desol_ours (r 0.995). Equivalently,
   pol_ref − pol_ours ≈ 0.30 × [Q(S) − Q(ASN)] (r 0.98). The reference charges roughly one third of the solvation
   change caused by orbital relaxation to polarization; we charge none of it.
3. **Ruled out:**
   - Charging the whole relaxation term to pol. It overshoots by about 3×: desol becomes ≈ 0 and pol is 17 kcal/mol
     too negative for Br2···NH3.
   - The electronic-only or nuclear-only part of ⟨Φ|v_SOL|Φ⟩. These are ±150 kcal/mol and uncorrelated (r < 0.2).
   - Solvation energy without the ½ factor (2Q). MAD 9.3.
   - Interaction with the frozen complex reaction field, V_X·q_S. MAD 6.8.
   - Q(ASN) − ΣQ(M) as desolvation. MAD 5.3.
   - No 1–3-term combination of Q and B has clean coefficients. The best is ≈ 0.36·[Q(S) − B(S,ASN)], with a residual
     of 0.4 kcal/mol.
4. **A weaker reaction field in the reference is unlikely.** The reference-implied complex solvation would be about
   25 % smaller (ClF···NH3: −18 vs −24 kcal/mol). That changes the complex free energy at first order, by about
   5 kcal/mol, so totals should then disagree, but they agree.

**Conclusion.** The published GKS-EDA(sol) equations (review Eqs. 12–14; Shen Eq. 6) do not pin down the pol/desol
boundary. The reference code (XEDA in GAMESS) uses a partition we cannot reconstruct from the stored densities with
any simple convention. Our partition is internally consistent: the six terms use SCRF orbitals and the gas
functional, and desolvation is the full PCM term. Until matched XEDA output or the EDA-PCM derivation (Su, Liu & Wu,
JCP 137, 034111, 2012) is available:
- Treat pol + desol as the validated quantity (MAD 0.5 kcal/mol).
- Quote pol and desol separately only with this caveat.

The HPLC patch results are unaffected in practice: desolvation there is ≤ ~1 kcal/mol, and the conclusions rest on
totals.

Next steps that would settle it (need approval or outside input):
- Obtain the 2012 EDA-PCM paper or the XEDA source.
- Run small diagnostic SCFs, e.g. IEF-PCM, a GEPOL-like cavity, or charge renormalisation on 3 strong complexes,
  to see which convention moves pol/desol by ⅓ of the relaxation term at fixed total.
