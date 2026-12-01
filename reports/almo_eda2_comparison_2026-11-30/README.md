# ALMO-EDA2 (GPU4PySCF) vs GKS-EDA (EDA_GPU), 2026-11-30

**Result.** On the two published GKS-EDA benchmark sets (25 complexes), GPU4PySCF's ALMO-EDA2 and our GKS-EDA agree on
the comparable terms:
- **Electrostatics:** MAD 0.42 kcal/mol (r 1.000).
- **Frozen interaction:** MAD 0.79.
- **Total interaction:** MAD 0.63. ALMO is more negative because it has no counterpoise correction.

ALMO-EDA2 also splits polarization from charge transfer, which GKS-EDA does not. On the GPU, our GKS-EDA is about
1.5× faster for the halogen-bond complexes.

## Setup
- **Cases:**
  - Tryptamine–water neutral dimer (Liu et al. 2017, Table 3).
  - The 24 gas-phase halogen bonds of Shen, Su & Wu 2018 (ESI Table S3).
  - The tryptamine radical cation is not included: GPU4PySCF's ALMO-EDA2 is closed-shell only.
- **Level:** M06-2X/aug-cc-pVDZ, direct integrals, our archived optimized geometries (the same ones as the GKS-EDA runs).
- **ALMO-EDA2:** `gpu4pyscf.properties.eda.eval_ALMO_EDA_2_energies` (GPU4PySCF 1.8.1), default grid (99, 590). Fragments use
  their own basis, as ALMO-EDA defines it, so there is no counterpoise. Dispersion is defined against HF, the code's
  default.
- **GKS-EDA:** archived results (counterpoise, grid level 3), and the published values.
- **Hardware:** RTX 4080 SUPER 16 GB, Ryzen 9 5950X. The run scripts are `run_almo.py` → `almo_results.json`, and
  `analyze_almo.py` → `comparison.json`.

**Environment fix needed.** `gpu4pyscf/lib/cusolver.py` loads `find_library('cusolver')`. That is the system CUDA 13.3
`libcusolver.so.12`, while CuPy uses the CUDA 12 `libcusolver.so.11` in `.env`. The mixed handle makes
`cusolverDnDsygvd` fail with INTERNAL_ERROR for every matrix, so ALMO-EDA2 crashed in its polarization step.
`run_almo.py` points that one binding at the `.env` library; eigenvalues then match SciPy to 2e-16. Our GKS-EDA never
uses this solver: GPU SCF diagonalizes in an orthogonalized basis through CuPy.

## Term mapping and agreement (kcal/mol, n = 25)

| Comparable quantity | ALMO-EDA2 | GKS-EDA | MAD vs ours | MAD vs published | r |
| --- | --- | --- | ---: | ---: | ---: |
| Electrostatics | classical electrostatic | electrostatic | 0.42 | 0.49 | 1.000 |
| Frozen interaction | frozen | ele + Pauli + corr/disp | 0.79 | 0.70 | 0.995 |
| Orbital relaxation | polarization + charge transfer | polarization | 1.33 | 1.27 | 0.997 |
| Total | total (no counterpoise) | total (counterpoise) | 0.63 | 0.80 | 0.999 |

The ALMO terms sum exactly to the total (largest residual 7e-15 kcal/mol).

## Reading
- **Electrostatics agree closely.** Both are the Coulomb interaction of the frozen monomer densities. ALMO is on average
  0.40 kcal/mol more negative. The likely reasons are own-basis vs counterpoise-basis monomer densities, and the grids.
- **ALMO is more negative in orbital relaxation (−1.3 on average) and in the total (−0.6).** This is the expected sign
  of basis-set superposition error. Without counterpoise, the relaxation can borrow the partner's basis functions. The
  largest difference is −3.9, for the strongly polarizing Br2···pyridine and ClF···pyridine.
- **Charge transfer is large in strong halogen bonds.** ALMO-EDA2 gives up to −24.5 kcal/mol (ClF···pyridine, 69 % of
  orbital relaxation). GKS-EDA counts this inside polarization. This is the main extra information ALMO-EDA2 offers.
- **ALMO's "electrostatic" term** (separate from the classical one) is a different, density-partitioned definition. It
  is not comparable with GKS electrostatics and is not used here.

## Timing (GPU)
- **Halogen bonds (n = 24):** median 44.9 s for ALMO-EDA2 vs 30.6 s for GKS-EDA. ALMO takes 1.37–2.49× as long, median
  1.54×.
- **Tryptamine–water:** 470 s vs 250 s. Our archived run used 50 % workload pacing, so ALMO's real factor here is larger.
- **The comparison is not exact:**
  - ALMO uses a finer grid, (99, 590), than our level 3.
  - ALMO runs extra steps: response-function subspaces, a constrained SCF and a full SCF.
  - Both codes ran with temperature guards; no cooldown pauses were needed in this run.

## Limits
- Closed-shell only on the ALMO side: no radical cation.
- No counterpoise on the ALMO side, so the total and orbital comparisons include BSSE.
- Different grids.
- The published references are GKS-EDA values. No published ALMO-EDA2 values for these systems were found, so ALMO
  itself is not validated here.
