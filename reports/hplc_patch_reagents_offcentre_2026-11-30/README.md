# Off-centre reagent placements on the C8 patch (2026-11-30)

Campaign: `runs/hplc_patch_reagents_offcentre_cpcm_def2svp/`. It adds 6 off-centre placements, 2 each for DEA⁺, BA⁺
and DBA⁺, to the centred placements from 10-28 and 11-11 (`reports/hplc_patch_sampling_2026-10-28/`,
`reports/hplc_patch_extended_2026-11-11/`).

The protocol is the same as before: M06-2X/def2-SVP C-PCM optimisation, then GKS-EDA(sol) on the silanol-free
three-chain C8 patch, then SMD-CDS (`nonpolar_hplc.py`). There were 8 seeds per reagent, built with the reagent N at
lateral r 4.5–9 Å (`examples/hplc/patch_reagents_offcentre/`). The xTB screen dropped DEA off_6 and BA off_0, the
lowest-dE_xTB seed of each, because their N slid to r 2.1 / 1.5 Å. That is the same pull towards the hollow seen for
the bases. Two seeds per reagent went to DFT (`screen/selection.json`). The queue ran from 2026-11-29 12:15 to 19:18
PST.

## Files
| File | Content |
| --- | --- |
| `check_patch_cases.py` → `cases.{json,log}` | The 11-11 per-placement checker, with the off-centre campaign added. New fields: `hollow_atoms` (guest heavy atoms at r < 2.5 Å, h < 8 Å), `rmin_heavy_below8`, `inserted` (N at r < 2.5 Å, h < 8 Å) |
| `check_summary.log` | Table of all DEA/BA/DBA placements: convergence, closure, topology, position, ΔE and EDA total |
| `fit.{json,log}` | `scripts/fit_patch_retention.py` on the pooled `cases.json` vs Donegan 2022 Table 4. Its new `flat` subset also drops placements with any heavy atom in the hollow |
| `summary.json`, `analysis.json`, `nonpolar.json`, `queue.log` | Run outputs. The "Basis not found" lines are stripped from the log; they are harmless, see `reports/hplc_patch_offcentre_2026-11-29/` |
| `patch_*_off_*/` | Optimised geometry, optimisation and EDA results |

Commands (run from the repo root):
```
.env/bin/python reports/hplc_patch_reagents_offcentre_2026-11-30/check_patch_cases.py reports/hplc_patch_reagents_offcentre_2026-11-30/cases.json
.env/bin/python scripts/fit_patch_retention.py --cases reports/hplc_patch_reagents_offcentre_2026-11-30/cases.json --data examples/hplc/donegan2022_table4.csv --output reports/hplc_patch_reagents_offcentre_2026-11-30/fit.json
```

## Checks
All 6 cases are clean. Optimisation and SCF converged, there are no broken or new bonds, and |closure| ≤ 7e-10 Eh.

| Placement | N h (Å) | N r (Å) | Heavy atoms in hollow | ΔE vs reagent minimum (kcal/mol) | EDA total |
| --- | ---: | ---: | ---: | ---: | ---: |
| DEA off_2 | 5.04 | 4.27 | 0 | 1.97 | −4.90 |
| DEA off_3 | 7.37 | 5.19 | 0 | 3.29 | −3.39 |
| BA off_7 | 8.18 | 2.89 | **4** | **0.00** | −5.58 |
| BA off_3 | 7.13 | 7.48 | 0 | 2.54 | −3.38 |
| DBA off_7 | 9.04 | 5.58 | 0 | 4.26 | −4.19 |
| DBA off_1 | 9.24 | 4.77 | 0 | 4.87 | −3.90 |

**BA off_7 is a hidden hollow case.** Its N stays outside the hollow (r 2.89 Å), but the butyl chain reaches down into
it, with 4 heavy atoms at r < 2.5 Å, closest r 0.49 Å. It becomes the lowest-energy BA placement and takes 51 % of the
BA Boltzmann weight. The N-only criterion used since 11-11 does not flag it. The fit therefore adds a `flat` set
(N outside the hollow and no heavy atom inside it). This also removes the centred BA_1, one HAA and one TBAA placement.

## Results
The other 5 off-centre placements lie 2.0–4.9 kcal/mol above their reagent's minimum. Their Boltzmann weight in the
pooled set is ≤ 0.014 each, so the pooled ("all") EDA totals barely move: DEA −6.32 → −6.29, BA −5.82 → −5.68,
DBA −8.70 → −8.69.

Per-reagent EDA total (Boltzmann, 298 K, kcal/mol). Off-centre = N outside the hollow; flat = also no heavy atom
inside it.

| Reagent (% ACN, dT20) | Centred, all (11-11) | Off-centre (11-11) | Pooled, all | Pooled, off-centre | Pooled, flat |
| --- | ---: | ---: | ---: | ---: | ---: |
| DEAA (10.2) | −6.32 | −4.25 (n 1) | −6.29 | −4.66 (n 3) | −4.66 (n 3) |
| TEAA (11.9) | −5.03 | −5.03 | −5.03 | −5.03 | −5.03 |
| DIPEAA (15.0) | −5.20 | −5.20 | −5.20 | −5.20 | −5.20 |
| BAA (16.3) | −5.82 | −4.63 | −5.68 | −5.33 (n 6) | −4.70 (n 4) |
| TPAA (27.2) | −5.42 | −5.42 | −5.42 | −5.42 | −5.42 |
| DBAA (32.9) | −8.70 | −5.16 | −8.69 | −5.07 (n 5) | −5.07 (n 5) |
| HAA (35.3) | −5.60 | −5.60 | −5.60 | −5.60 | −5.65 (n 4) |
| TBAA (not eluted) | −7.08 | −7.08 | −7.08 | −7.08 | −7.10 (n 4) |

Fit vs % ACN at elution of dT20 (n 7; the mean-only model has LOO RMSE 11.2):

| Descriptor | r | LOO RMSE | ρ (n 7) | ρ (+TBA, n 8) |
| --- | ---: | ---: | ---: | ---: |
| logD (baseline) | 0.77 | 7.5 | 0.61 | 0.74 |
| EDA total, Boltzmann, off-centre, 11-11 | 0.74 | 8.1 | 0.75 | 0.83 |
| EDA total, Boltzmann, off-centre, pooled | 0.65 | 9.1 | 0.79 | 0.86 |
| EDA total, Boltzmann, flat, pooled | 0.72 | 8.1 | 0.75 | 0.83 |
| EDA + CDS, Boltzmann, off-centre, pooled | 0.72 | 8.1 | 0.71 | 0.81 |
| EDA + CDS, Boltzmann, flat, pooled | 0.75 | 7.9 | 0.57 | 0.71 |
| EDA total, Boltzmann, all, pooled | 0.45 | 12.8 | 0.25 | 0.45 |

1. **The DEA outlier is confirmed as a hollow effect.** With 3 non-inserted DEA placements instead of 1, DEA stays the
   weakest binder off the hollow (−4.66, tied with flat BA at −4.70; TEA/DIPEA/TPA/DBA are −5.0 to −5.4). The
   off-centre placements are ≥ 2 kcal/mol above the inserted ones, so DEA strongly prefers the hollow.
2. **Nothing beats logD.** The best single descriptor of the whole search is still logD (LOO 7.5; p_select 0.39, i.e.
   a shuffled target finds an equally good fit 39 % of the time). The flat EDA + CDS (LOO 7.9) comes close. The
   off-centre EDA total gets worse than on 11-11 (r 0.74 → 0.65) only because BA off_7 brings a chain-in-hollow
   placement into that set. With the stricter flat set it returns to the 11-11 numbers (r 0.72, ρ 0.75–0.83).
3. **The shape anomaly remains.** HAA (more retained than logD predicts) and DIPEAA (less retained) are still not
   reproduced. Off the hollow, DBA (−5.07) and HAA (−5.6) bind about like TEA (−5.0), but they elute at about 3× the
   % ACN.
4. **dT60** gives the same picture: logD LOO 9.0, flat EDA total 10.5, flat EDA + CDS 10.0.

## Conclusion
Re-sampling DEA, BA and DBA away from the hollow does not change the 11-11 picture. The hollow drives the raw EDA
ranking: for all three reagents, the lowest-energy placement has atoms in the hollow. Without the hollow, the EDA total ranks the reagents
about as well as logD (ρ 0.75–0.83), but it never explains elution better than logD.

The new case shows that excluding placements by N position alone is not enough: an alkyl chain can occupy the hollow
while N stays outside. Any future patch analysis should use the heavy-atom (`flat`) criterion.

## Caveats
- 2 DFT placements per reagent off-centre, so the flat sets have only 3–5 placements per reagent.
- n 7 reagents with many descriptors tested; any single good fit is a hypothesis, not a validation.
- The same model gaps as before apply: a bare 3-chain C8 patch with no chain packing, a single reagent cation, and no
  analyte.
