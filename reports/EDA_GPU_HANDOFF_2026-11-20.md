# EDA_GPU handoff — 2026-11-20

Previous: `reports/EDA_GPU_HANDOFF_2026-11-18.md`.

## State
- The bases queue (`runs/queue_hplc_patch_bases.full.sh`) finished at 2026-11-20 08:19 PST ("queue done" in
  `runs/hplc_patch_bases.log`). It took about 33 h, against the ~2 days estimated.
- Results are in `runs/hplc_patch_bases_cpcm_def2svp/`: 20 cases (5 placements × A/C/G/U), all `eda: success`. Bonding
  topology was preserved in all of them and max |closure residual| is 5.7e-10 Eh. `nonpolar.json` (SMD CDS
  water/acetonitrile, buried SASA) and `analysis.json` were written.
- Nothing is running. The GPU is idle (44 °C). The systemd unit has exited.

## Per-base results (lowest optimized PCM energy placement, GKS-EDA(sol) total, kcal/mol)
| Base | Best placement | EDA total (best) | EDA range over 5 placements |
| --- | --- | ---: | --- |
| A | A_1 | −11.58 | −11.58 … −6.23 |
| G | G_2 (G_0 +0.06) | −10.61 | −10.65 … −8.65 |
| U | U_4 (U_1 +0.24) | −10.83 | −10.83 … −8.12 |
| C | C_1 (C_4 +0.18) | −7.50 | −9.34 … −7.02 |

The grouping is now fixed: `scripts/analyze_hplc.py` groups single-index placement names per guest, and
`analysis.json` was regenerated. Near-degenerate minima (G, U, C within 0.25 kcal/mol) make the best-placement
values sensitive, so a Boltzmann or range-based comparison is more robust.

The log has ~9.5k "Basis not found for atom N H" lines from the nonpolar (SMD CDS) step. The earlier extended run
shows the same warnings, and the CDS values are populated.

## Base retention comparison (done 2026-11-20)
`reports/hplc_patch_bases_2026-11-20/` (new script `scripts/compare_base_retention.py`, data
`examples/hplc/maurer2025_fig9_ntp.csv` = Maurer 2025 Fig. 9 NTP times read off the figure: C 1.50 < U 1.87 < G 1.99 <
A 2.82 min). The Boltzmann EDA total gives C −8.25 > U −9.64 > G −10.61 > A −11.52, so ρ = −1 (p = 1/24). Dropping
one placement keeps ρ = −1 in 19/20 cases. The bootstrap gives the exact order in 49 % of resamples. With CDS, U and G
swap (ρ −0.8). The base inversion seen with the silanol proxy is gone on the patch. Purines put more ring atoms on the
chains.

Hollow check (also 2026-11-20, `check_base_hollow.py`): 15/20 base placements have the ring inside the patch's central
hollow (r < 2.5 Å, h < 8 Å), and those carry nearly all the Boltzmann weight. The 5 off-centre placements alone give
ρ +0.4. So the order depends on the hollow, the same artefact as DEA⁺. The VALIDATION.md section and the README were
updated with this caveat.

## Next
Do not start another run without asking (memory `no-new-runs-after-bases`). Open options: off-centre re-sampling of the bases
(tests the hollow dependence) and of DEA/BA/DBA. The 4-chain test is dropped (memory `hardware-size-limit`).

## Later 2026-11-20
- The user will not use own/company retention data; comparisons use published data only (memory `literature-data-only`).
  README §6 updated.
- Paper direction discussed: software/method paper first, with HPLC as the demonstration chapter.
- Literature search: `reports/literature_search_2026-11-20.md`. Best leads:
  - Sturm 2007 NAR: 72 DNA oligos, TEAA, PS-DVB, Table S1, with G→A / G→C swaps.
  - Shen/Su/Wu 2018 PCCP: solvated GKS-EDA of halogen bonds, as an external GKS-EDA(sol) check.
  Both SIs block automated download, so the user needs to download them manually.
- The user downloaded the Sturm SI, the Gilar 2002 paper and the Shen 2018 paper (no ESI), plus the Rahal paper.
  Comparison: `reports/literature_comparison_2026-11-20/`. Sturm at 80 °C gives T > A > C ≈ G, in agreement with
  Gilar. The EDA agrees on A > C and A > G, but puts G above C by 2.4 kcal/mol (the oligos show no G/C gap). T was not
  modelled.
- Shen 2018 main-text tables are ωB97X-D only; reproducing them needs range-separated hybrid support in `eda`. The
  M06-2X tables are only in the ESI, which was not downloaded.

## Next-step options with time estimates (2026-11-20, user said: save, don't start anything)
Nothing is running and no run should start without the user's OK. The estimates come from the bases run: one patch
geometry optimization takes 1.3–5.7 h (mean ≈ 2.5 h), the EDA step takes minutes, and the last 12 cases took 33 h.

| Option | Scope | Compute | Total to results |
| --- | --- | --- | --- |
| 1. Off-centre bases + dT (recommended) | ~15 off-centre placements (3 each, A/C/G/U/dT) + ~5 centred dT ≈ 20 cases | ~45–55 h GPU | ~2–2.5 days (+~2 h setup, ~2 h analysis) |
| 2a. Shen 2018 check, ESI route | User downloads ESI (M06-2X tables) from RSC; small halogen-bond complexes | ~1–2 h | ~½–1 day |
| 2b. Shen 2018 check, ωB97X-D route | Add range-separated exchange (+ D2) to all EDA terms in `eda`, validate, then run | ~2 h | ~3–5 days (coding; least certain) |
| 3. Off-centre DEA/BA/DBA | ~2 placements per reagent ≈ 6 cases | ~10–15 h GPU | ~1 day |

Options 1 and 2a can run in parallel (2a's jobs are small), so doing both gives results in ~2.5 days. Option 3 is low
priority because logD already explains the reagent data better than the EDA does.
