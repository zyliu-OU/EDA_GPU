# Off-centre base placements and deoxythymidine on the C8 patch (2026-11-29)

Campaigns:
- `runs/hplc_patch_bases_offcentre_cpcm_def2svp/`: 15 off-centre placements, 3 each for A/C/G/U/dT.
- `runs/hplc_patch_bases_cpcm_def2svp/`: 5 new centred dT placements (`patch_residue_T_*`) alongside the 20 A/C/G/U
  placements from 11-20.

Protocol is the same as `reports/hplc_patch_bases_2026-11-20/`: M06-2X/def2-SVP C-PCM optimisation, then GKS-EDA(sol)
on the silanol-free three-chain C8 patch.

The off-centre seeds come from `scripts/build_hplc_patch_offcentre.py`, which places the base-ring centroid at lateral
r 4.5–9 Å and h 3–10 Å. They were then run through the xTB screen `scripts/screen_hplc_patch.py --off-centre 3.0`, which
drops seeds that slide to r < 3 Å during the xTB optimisation, and the best 3 per base went to DFT. dT is capped
2′-deoxythymidine with the same caps and conformer windows as the RNA residues. All 20 new cases are clean:
optimisation and EDA converged, topology preserved, |closure| ≤ 3.7e-10 Eh. The queue ran from 2026-11-25 to
2026-11-28, with one reboot.

## Files
| File | Content |
| --- | --- |
| `check_base_hollow.py` | Hollow check from 11-20, now taking the campaign and seed folder as arguments. For A/C/G/U centred it reproduces the 11-20 `hollow.log` exactly |
| `hollow_offcentre.{json,log}`, `hollow_centred.{json,log}` | Base-ring and P positions in the patch frame, plus the inserted flag (r < 2.5 Å and h < 8 Å) |
| `base_retention_offcentre.{json,log}` | `scripts/compare_base_retention.py` on the off-centre campaign vs Maurer 2025 NTP times |
| `pooled_analysis.py` → `pooled.{json,log}` | Per-base Boltzmann values (298 K) for the centred, off-centre, pooled, pooled-inserted and pooled-flat sets, with Spearman ρ vs Maurer (C<U<G<A) and Sturm 80 °C (G −0.02, C 0, A +0.22, T +0.36 min), and a within-base placement bootstrap (2000 draws) |
| `make_fig.py` → `bases_offcentre.png` | Figure (copied to `docs/figures/hplc_bases_offcentre.png`); run with a Python that has matplotlib |

Commands (run from the repo root):
```
.env/bin/python reports/hplc_patch_offcentre_2026-11-29/check_base_hollow.py runs/hplc_patch_bases_offcentre_cpcm_def2svp examples/hplc/patch_bases_offcentre reports/hplc_patch_offcentre_2026-11-29/hollow_offcentre.json
.env/bin/python reports/hplc_patch_offcentre_2026-11-29/check_base_hollow.py runs/hplc_patch_bases_cpcm_def2svp examples/hplc/patch_bases reports/hplc_patch_offcentre_2026-11-29/hollow_centred.json
.env/bin/python scripts/compare_base_retention.py runs/hplc_patch_bases_offcentre_cpcm_def2svp --data examples/hplc/maurer2025_fig9_ntp.csv --seeds examples/hplc/patch_bases_offcentre --output reports/hplc_patch_offcentre_2026-11-29/base_retention_offcentre.json
.env/bin/python reports/hplc_patch_offcentre_2026-11-29/pooled_analysis.py
```

## Checks
- **Hollow.** 13 of the 15 off-centre placements stayed on the flat chain surface. A_off_4 (r 2.47 Å, on the
  threshold) and U_off_0 (r 1.63 Å) slid into the hollow during DFT. Of the 5 centred dT placements, 3 are inserted
  (T_0/1/2). Over all 40 placements, 20 are inserted and 20 are flat.
- **"Basis not found" warnings** (19k lines in `runs/hplc_patch_offcentre.log`; also 4–10k in earlier patch logs).
  These come from `src/eda_gpu/cds.py`, which builds a PySCF `Mole` with `basis={}` because SMD-CDS needs only the
  geometry. PySCF prints one warning per atom for each build. They are harmless: all 40 cases have finite CDS values.
- **Grouping.** `analyze_hplc.py` groups `patch_residue_<B>_off_<k>` as `patch_residue_<B>_off`, with 3 placements
  each. `compare_base_retention.py` picks up the `_off_` names through its `patch_<model>_` prefix.

## Results (EDA total, kcal/mol; more negative = more strongly bound)

![Bases, centred and off-centre](bases_offcentre.png)

| Set (Boltzmann, 298 K) | C | U | G | A | dT | ρ vs Maurer (n 4) | ρ vs Sturm (n 4) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Centred (5 per base) | −8.25 | −9.64 | −10.61 | −11.52 | −9.84 | **−1.00** (p 0.04) | 0.00 |
| Off-centre (3 per base) | −8.36 | −8.02 | −9.68 | −9.43 | −8.12 | −0.60 | +0.80 |
| Pooled (8 per base) | −8.26 | −9.57 | −10.61 | −11.52 | −9.82 | **−1.00** (p 0.04) | 0.00 |
| Pooled, inserted only (3–5) | −9.17 | −9.63 | −10.63 | −11.52 | −9.84 | −1.00 | 0.00 |
| Pooled, flat only (3–5) | −7.68 | −9.14 | −8.66 | −7.42 | −8.11 | +0.40 | +0.40 |

The expected sign is negative: stronger binding should mean more retention. Sturm gives T > A > C ≈ G (G −0.02 vs
C 0 min, effectively tied).

1. **Off-centre placements are higher in energy, so pooling changes nothing.** Within each base, the lowest
   off-centre placement lies above the centred minimum by A 3.3, C 0.8, G 5.4, dT 2.8 and U 1.7 kcal/mol. The
   off-centre placements carry Boltzmann weight of only C 0.13, U 0.05, and ≤ 0.01 for the others. The pooled values
   therefore equal the centred ones, and the bootstrap gives the exact Maurer order in 50 % of resamples (49 % centred).
2. **On the flat chain surface the base order is lost.** Off-centre seeds alone give ρ −0.6, with the purines (G, A)
   still strongest. That is weak: A > C in 80 % of bootstrap resamples, and purines above both pyrimidines in 51 %.
   With every non-inserted placement from both campaigns (flat only), A becomes the weakest binder (ρ +0.4). Inserted
   placements average −9.04 kcal/mol, against −7.90 for flat ones.
3. **dT does not reproduce T > A.** Centred dT (−9.84) falls between U (−9.64) and G (−10.61). A is 1.7 kcal/mol
   stronger, and T > A holds in only 23 % of bootstrap resamples. dT is not clearly stronger than U either (48 %),
   although it differs by the 5-methyl and the missing 2′-OH. Against Sturm the model gives ρ 0.0 (centred/pooled)
   and +0.8 (off-centre, wrong sign). The strongest published base trend is not reproduced in any set.

## Conclusion
The 11-20 result, C < U < G < A matching NTP retention, comes entirely from bases enclosed in the 3-chain patch's
central hollow. Hollow placements are lower in energy than flat ones, so they dominate any Boltzmann average. Bases
lying on the flat chain surface do not rank as measured. dT, which carries the largest published increment (T > A in
Sturm and Gilar), binds like U in this model. The base–chain contact model therefore separates purines from
pyrimidines only where the base can be enclosed. It does not explain the published base-composition trend of
oligonucleotides.

## Caveats
- 3 off-centre placements per base. The flat-surface sample (20 placements, 3–5 per base) is still small, and the
  spread between placements (≈ 3 kcal/mol) is larger than the gaps between bases.
- T vs U is not a pure methyl effect: dT is DNA (no 2′-OH), U is an RNA residue.
- Same model–experiment gap as before: −1 capped monophosphate on a bare 3-chain C8 patch, no reagent. Maurer
  measured NTPs (−4) with BA/TPA on C18; Sturm measured DNA oligonucleotides with TEAA on PS-DVB.
