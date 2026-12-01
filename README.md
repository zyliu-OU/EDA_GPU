# EDA_GPU: GPU-accelerated GKS-EDA and its application to ion-pair reversed-phase HPLC of RNA

**Research report, last updated 2026-11-30. Status: research prototype under active development.**

## Abstract

EDA_GPU is an independent, open-source implementation of generalized Kohn–Sham energy decomposition analysis (GKS-EDA)
and its implicit-solvent extension GKS-EDA(sol). It runs on CPU (PySCF) and GPU (GPU4PySCF). Until now, GKS-EDA was
available only in the XEDA program.

- **Validation.**
  - Gas phase: two published benchmarks are reproduced, tryptamine–water to ≤ 0.20 kcal/mol per term and 24 halogen
    bonds to ≤ 0.38 kcal/mol mean absolute deviation (MAD).
  - Water: every term of the halogen-bond set is reproduced to ≤ 0.62 kcal/mol MAD.
  - CPU and GPU agree to 1.8 × 10⁻⁸ Eh per term.
- **Desolvation convention.** XEDA's desolvation term also contains each molecule's electronic distortion energy in
  solvent. The published equations do not say so. Without it, up to 8 kcal/mol is booked under polarization instead.
  Both conventions are available.
- **Speed.** On one 16 GB consumer GPU the code is 3–7× faster than on the CPU, from about 250 basis functions.
- **Application.** The method was applied to ion-pair reversed-phase (IP-RP) HPLC of RNA and compared with published
  retention data only.
  - On a three-chain C8 model, the EDA ranks the bases C < U < G < A, matching measured nucleotide retention. This
    holds only for bases enclosed in the model's central hollow.
  - The reagent ranking reaches ρ 0.75–0.83 away from the hollow, but no EDA descriptor beats the reagents' logD.

The application results are exploratory: small models, 5–8 placements per complex.

## Key findings

| # | Finding | Section |
| --- | --- | --- |
| 1 | Gas-phase GKS-EDA reproduces published values: tryptamine–water ≤ 0.20 kcal/mol per term; 24 halogen bonds ≤ 0.38 kcal/mol MAD | [§3.2](#32-gas-phase-benchmarks), [§3.3](#33-solvated-benchmark-shen-2018) |
| 2 | Solvated GKS-EDA reproduces Shen 2018 in water: all terms ≤ 0.62 kcal/mol MAD | [§3.3](#33-solvated-benchmark-shen-2018) |
| 3 | XEDA's desolvation includes solute distortion; ignoring it shifts up to 8 kcal/mol from desolvation to polarization | [§2.2](#22-energy-decomposition), [§3.3](#33-solvated-benchmark-shen-2018) |
| 4 | The GPU is 3–7× faster than the CPU from ~250 basis functions; 16 GB limits models to a 3-chain C8 patch | [§3.4](#34-performance-and-hardware-limits) |
| 5 | The ion-pair energy per phosphate is almost independent of the base, so retention through the reagent counts charges | [§4.2](#42-ion-pairs-and-ternary-complexes) |
| 6 | Reagent order on the C8 patch: ρ 0.45–0.7, rising to 0.75–0.83 away from the hollow; logD still fits elution best | [§4.3](#43-reagents-on-the-c8-patch) |
| 7 | Base order C < U < G < A matches measured nucleotide retention, but only for bases in the hollow; dT binds like U, so T > A is not reproduced | [§4.4](#44-rna-bases-on-the-c8-patch) |

## Contents

1. [Introduction](#1-introduction)
2. [Methods](#2-methods)
3. [Validation](#3-validation)
4. [Application: IP-RP HPLC of RNA](#4-application-ip-rp-hplc-of-rna)
5. [Discussion and limitations](#5-discussion-and-limitations)
6. [Conclusions and next steps](#6-conclusions-and-next-steps)
7. [Reproducing the results](#7-reproducing-the-results)
8. [Appendix](#8-appendix)
9. [References](#references)

## 1. Introduction

GKS-EDA (Su et al. 2014; review 2020) splits an interaction energy into electrostatic, exchange, repulsion,
polarization, generalized correlation and dispersion terms. GKS-EDA(sol) adds a desolvation term for molecules in
implicit solvent. The reference implementation, XEDA, runs inside GAMESS and is not openly distributed. GPU4PySCF
includes a GPU EDA, but it is a different method (ALMO-EDA2) and has no solvent. We found no other open or GPU
implementation of GKS-EDA, and no GPU solvated EDA of any kind.

The project has two aims:

1. **Method.** A faithful, documented implementation of the published GKS-EDA definitions on CPU and GPU, checked
   against published results.
2. **Application.** Use the decomposition to explain published IP-RP HPLC retention trends of RNA: why some
   alkylammonium reagents retain RNA more strongly, and how base composition shifts retention.

The project is not a port of XEDA or GAMESS and does not predict retention times. It uses published data only.

## 2. Methods

### 2.1 Implementation

| Capability | Status |
| --- | --- |
| GKS-EDA, six terms, counterpoise ghost-basis fragments | Restricted and unrestricted, CPU and GPU; matches published benchmarks |
| GKS-EDA(sol) with C-PCM / IEF-PCM | CPU and GPU; matches Shen 2018 in water; `desol_convention` `pcm` (default) or `xeda` |
| DFT energies, analytic gradients, geometry optimization (geomeTRIC) | Tested on CPU and GPU; frozen atoms and constraints |
| Inputs and results | XYZ + JSON metadata (charge, spin, fragments); JSON results with settings, versions, hardware, timing |
| HPLC analysis | Three-body terms, SMD-CDS nonpolar term, buried SASA, hollow checks, retention fits |
| Safety | GPU/CPU temperature guards and duty-cycle pacing; a GPU request never falls back to the CPU |

Supported functionals for the EDA: B3LYP, B3LYP5, PBE0 and M06-2X (no range-separated or nonlocal functionals, no ECP
basis sets yet). The CLI provides `inspect`, `singlepoint`, `optimize`, `validate`, `eda-prepare`, `eda`, `monitor`
and `status`.

### 2.2 Energy decomposition

`eda` uses the Su–Li orbital intermediates on Kohn–Sham orbitals, counterpoise fragment references and direct
integrals. Pauli = exchange + repulsion. Explicit dispersion is zero for the supported functionals.

GKS-EDA(sol) runs every reference SCF in a PCM reaction field and evaluates the gas-form terms at the solvated
densities. Monomers sit in the complex's cavity with only their own nuclei. Two desolvation conventions give the same
total:

| Convention | Desolvation contains | Polarization contains | Cost |
| --- | --- | --- | --- |
| `pcm` (default) | the change in electrostatic solvation energy only | the solute's distortion energy in solvent | as before |
| `xeda` | also each state's distortion energy, measured against a gas-phase SCF at the same geometry | the rest | 3 extra gas SCFs per EDA |

Use `xeda` (CLI `--desol-convention xeda`) to compare with XEDA/GAMESS numbers. Details:
[specification](docs/GKS_EDA_SOL_SPEC.md), [methods](docs/METHODS.md), [GKS-EDA source gate](docs/GKS_EDA_SPEC.md).

### 2.3 HPLC setup

- **Level of theory:** M06-2X/def2-SVP in C-PCM water (ε 78.36, Bondi × 1.2 radii). Optimizations are density-fitted
  on the GPU; the EDA uses direct integrals.
- **Sampling:** seeds refined with GFN2-xTB/ALPB. Each complex gets 5 placements, more where noted, weighted by a
  Boltzmann factor of the optimized energy (298 K).
- **Nonpolar term:** SMD-CDS at the complex geometry.
- Models and their limits: [HPLC models](docs/HPLC_MODELS.md).

### 2.4 Test computer

AMD Ryzen 9 5950X (16 cores), NVIDIA RTX 4080 SUPER (16 GB), 30 GiB RAM, Ubuntu 26.04, Python 3.12.13, PySCF 2.14.0,
GPU4PySCF 1.8.1, CuPy 14.2.0, geomeTRIC 1.1.1. These are test specifications, not requirements. Every result JSON
records its own hardware, versions and settings.

## 3. Validation

### 3.1 Numerical consistency

- **Tests:** 48 local tests pass, including GPU tests. GitHub CI runs the CPU tests.
- **CPU vs GPU:** EDA terms agree to 1.8 × 10⁻⁸ Eh, energies to 9 × 10⁻¹² Eh, gradients to 7 × 10⁻⁷ Eh/bohr.
- **Psi4 cross-check:** energies and gradients (RKS, UKS, exact and density-fitted) agree in 21/21 cases, up to 425
  basis functions.
- **Solvated checks:** vacuum limit (1.6 × 10⁻⁹ Eh), screening at separation, C-PCM and IEF-PCM CPU/GPU agreement
  (≤ 9.6 × 10⁻⁹ Eh), PCM gradients against finite differences.
- **Every run:** the terms must add up to the total within 10⁻⁸ Eh.

Details: [validation](docs/VALIDATION.md).

### 3.2 Gas-phase benchmarks

![Tryptamine–water GKS-EDA components vs Liu et al. 2017](docs/figures/validation_tryptamine.png)

**Figure 1.** M06-2X/aug-cc-pVDZ GKS-EDA of the tryptamine–water dimer, neutral and radical cation, against Liu et al.
2017 Table 3. Every deviation is within ±0.2 kcal/mol.

| Neutral dimer (kcal/mol) | EDA_GPU | Liu 2017 |
| --- | ---: | ---: |
| Electrostatic | −17.279 | −17.34 |
| Pauli | 19.535 | 19.69 |
| Polarization | −7.048 | −7.07 |
| Generalized correlation | −5.489 | −5.54 |
| Total | −10.282 | −10.27 |

The paper gives no Cartesian coordinates, so the geometry was rebuilt from its SI. The second gas-phase benchmark,
24 halogen bonds, is in §3.3.

### 3.3 Solvated benchmark: Shen 2018

Shen, Su & Wu 2018 report GKS-EDA(sol) for halogen bonds (BrF, ClF, Br2, Cl2 × six acceptors) at M06-2X/aug-cc-pVDZ.
We re-optimized all 24 complexes in gas and C-PCM water (UFF × 1.1 radii); the ESI gives bond lengths but no
coordinates. Our bond lengths match theirs to 0.004 Å. MAD against ESI Tables S3 and S11 (kcal/mol):

| Term | Gas (n = 24) | Water, `pcm` (n = 23) | Water, `xeda` (n = 23) |
| --- | ---: | ---: | ---: |
| Electrostatic | 0.17 | 0.28 | 0.28 |
| Pauli | 0.35 | 0.40 | 0.40 |
| Polarization | 0.15 | 2.14 | **0.40** |
| Desolvation | — | 2.09 | **0.36** |
| Correlation + dispersion | 0.34 | 0.29 | 0.29 |
| Total | 0.38 | 0.62 | 0.62 |

- **Why the conventions differ.** The EDA-PCM paper (Su, Liu & Wu 2012) and the XEDA paper (Tang et al. 2021) say
  XEDA computes desolvation from GAMESS solvation free energies. Those are measured against a separate gas-phase SCF,
  so they include the energy each molecule spends distorting its electron cloud. Adding that term to our desolvation
  closes the gap.
- **Remaining differences.** 18 of 23 complexes agree within 0.5 kcal/mol. BrF···NH3 is off by 3.0, likely due to
  surface tessellation or geometry differences.
- **Not covered.** I2 complexes (no ECP support yet). Cl2···pyridine in water becomes ion-pair-like and is skipped,
  as in the paper.
- Solvated results still report `scientifically_validated: false`, because the XEDA II BH₃–NH₃ manual example
  remains unexplained.

Archive and per-complex tables: `reports/xb_shen2018_2026-11-29/`.

### 3.4 Performance and hardware limits

![CPU vs GPU timing and patch memory](docs/figures/performance_scaling_memory.png)

**Figure 2.** (a) Median wall time for energy + gradient and for a complete GKS-EDA. The GPU is 3–7× faster than the
CPU from ~250 basis functions and slower for tiny systems. (b) GPU memory for C8 patches: the 7-chain patch ran out
of the 16 GB (peak 15.3 GB), so the HPLC study uses the 3-chain patch.

GPU4PySCF's direct J/K uses hybrid CPU/GPU internals, so the workflow is not all-GPU.
[Benchmark data](reports/benchmark_scaling_2026-10-18.json).

## 4. Application: IP-RP HPLC of RNA

### 4.1 Model systems and data

![Optimized model systems](docs/figures/hplc_structures.png)

**Figure 3.** Optimized models: capped RNA residue (−1), alkylammonium reagents, and C8 stationary-phase models.

| System | What it models | Archive (`reports/`) |
| --- | --- | --- |
| Ion pair (residue···reagent) | Phosphate–ammonium salt bridge | `hplc_ionpair_2026-10-19/`, `hplc_reagents_2026-10-21/` |
| Residue or reagent on a silanol C8 proxy | Adsorption on octyldimethylsilyl–O–Si(OH)₃ | `hplc_surface_2026-10-19/` |
| Ternary complexes | Residue on silanol ("direct") or held only by the reagent ("ionic") | `hplc_ternary_2026-10-20/`, `hplc_bridged_2026-10-22/` |
| Silanol-free 3-chain C8 patch | Three tethered octane chains, no polar sites | `hplc_patch_*` |

**Published data.** Donegan, Nguyen & Gilar 2022 (13 alkylamines, oligo-dT on C18, % acetonitrile at elution) and
Maurer et al. 2025 (large RNA; Fig. 9 gives nucleotide retention on C18). Both rank TEA < DIPEA < DBA < HA < TBA.

### 4.2 Ion pairs and ternary complexes

![Pair interactions in the two adsorption modes](docs/figures/hplc_pair_diagram.png)

**Figure 4.** Pair interactions in the direct (silanol-bound) and ionic (reagent-bridged) adsorption modes.

- **The ion pair barely depends on the base** (TEAH⁺: A −18.8, C −19.7, G −19.6, U −20.0 kcal/mol). Each phosphate
  contributes about the same binding, so retention through the reagent counts charges. This matches length-based
  separation with hydrophobic reagents.
- **In the bridged complex the residue never touches the phase** (residue···phase ≈ 0, three-body term ≈ 0). Only
  direct contact can tell sequences apart, consistent with weak reagents keeping sequence selectivity.
- **Pairing strength does not set the reagent ranking.** Hexylammonium pairs most weakly yet is among the most
  retained.
- **The silanol proxy is dominated by H-bonds** (−11 to −13 kcal/mol vs −2 to −4 for chain contact). Maurer's
  silanol-free column shows the same reagent order, so retention must come from hydrophobic contact. This led to the
  silanol-free patch.

### 4.3 Reagents on the C8 patch

![Reagent–patch decomposition](docs/figures/hplc_patch_reagent_components.png)

**Figure 5.** GKS-EDA(sol) terms of reagent⁺···C8-patch binding (Boltzmann average), ordered by published retention.
Binding is dispersion-like: generalized correlation dominates.

![logD and EDA vs % ACN at elution](docs/figures/hplc_reagent_retention_fit.png)

**Figure 6.** % acetonitrile at elution (Donegan 2022) against (a) logD, (b) the EDA total over all placements and
(c) the EDA total without placements in the hollow. Leave-one-out (LOO) RMSE of a mean-only model: 11.2 % ACN.

- **Order.** For five reagents, ρ = 0.7 against the published order; for eight, ρ = 0.45. Small DEA⁺ falls into the
  open hollow at the centre of the 3-chain patch.
- **Away from the hollow** (extra off-centre placements for DEA, BA and DBA; hollow placements excluded by any heavy
  atom), the EDA total reaches ρ 0.75–0.83 and LOO RMSE 8.1 % ACN.
- **logD is still the best single descriptor** (LOO RMSE 7.5). A permutation test finds an equally good fit for a third
  of shuffled targets.
- **Robust to settings:** Bondi × 1.4 radii give ρ 0.5–0.7; an acetonitrile dielectric changes the EDA by
  < 0.03 kcal/mol; aug-cc-pVDZ ranks agree with def2-SVP (ρ 0.9).

Archives: `reports/hplc_patch_2026-10-27/`, `hplc_patch_extended_2026-11-11/`, `hplc_retention_fit_2026-11-11/`,
`hplc_patch_reagents_offcentre_2026-11-30/`.

### 4.4 RNA bases on the C8 patch

Target data: nucleotide retention on C18 with butylamine/tripropylamine (Maurer 2025 Fig. 9),
**CTP 1.50 < UTP 1.87 < GTP 1.99 < ATP 2.82 min**. Oligonucleotide data rank T > A > C ≈ G (Sturm 2007, Gilar 2002).

![Base binding vs nucleotide retention](docs/figures/hplc_base_vs_retention.png)

**Figure 7.** EDA total per base on the C8 patch against nucleotide retention time. Large dots: Boltzmann average;
small dots: single placements.

![Bases, centred and off-centre](docs/figures/hplc_bases_offcentre.png)

**Figure 8.** EDA total per placement, centred (circles) and off-centre (triangles). Filled markers: base ring in the
hollow. Bars: pooled Boltzmann average.

| Boltzmann EDA total (kcal/mol) | C | U | G | A | dT | ρ vs nucleotide t_R |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Centred placements (5 per base) | −8.25 | −9.64 | −10.61 | −11.52 | −9.84 | −1.00 |
| Pooled with off-centre (8 per base) | −8.26 | −9.57 | −10.61 | −11.52 | −9.82 | −1.00 |
| Flat chain surface only | −7.68 | −9.14 | −8.66 | −7.42 | −8.11 | +0.40 |

- **The measured order is reproduced** (ρ = −1, exact permutation p = 1/24). Purines lay more ring atoms on the chains,
  gaining dispersion-like energy. With the silanol proxy, C had bound most strongly instead.
- **It depends on the hollow.** The placements with the base ring inside the hollow carry nearly all the Boltzmann
  weight. On the flat chain surface the order is lost.
- **dT binds like U** (−9.84 vs −9.64), so T > A is not reproduced. Note that dT also lacks the 2′-OH, so T vs U is not
  a pure methyl effect.
- **The gaps are small.** Neighbouring bases differ by ~1 kcal/mol, less than the 4–5 kcal/mol spread between
  placements.

Archives: `reports/hplc_patch_bases_2026-11-20/`, `hplc_patch_offcentre_2026-11-29/`,
`literature_comparison_2026-11-20/`.

## 5. Discussion and limitations

- **Model vs experiment.** A −1 capped monophosphate on a bare 3-chain patch is compared with −4 triphosphates and
  oligonucleotides on C18. The comparison tests only whether base–chain and reagent–chain contact can rank them.
- **The central hollow** of the 3-chain patch drives both the DEA⁺ outlier and the base order. Whether a real C18 phase
  has such enclosing sites is unknown. Larger chain models exceed the 16 GB GPU.
- **Statistics.** With 4–5 bases and 5–8 reagents, no correlation is statistically established.
- **Solvent.** C-PCM has no cavitation term; the SMD-CDS term changes no reagent rank. HFIP, counter-anions, explicit
  acetonitrile, reagent concentration and RNA structure are not modelled.
- **Method.** No ECP basis sets, a limited functional set, no SMD in the EDA. One Shen 2018 complex (BrF···NH3) keeps a
  3 kcal/mol desolvation difference, and the XEDA II BH₃–NH₃ example is unexplained.

## 6. Conclusions and next steps

GKS-EDA and GKS-EDA(sol) now run on CPU and GPU and reproduce published XEDA results in gas and water, once the
desolvation convention is matched. For HPLC, the decomposition gives a consistent picture: retention through the
reagent counts charges, and direct contact with a hydrophobic phase separates purines from pyrimidines. But the base
order appears only for bases enclosed by chains, and no EDA descriptor beats logD for the reagents.

Next steps:
1. A methods paper (outline in progress).
2. ECP support, so the I2 complexes complete the Shen 2018 set.
3. A broader gas-phase benchmark. (Done: GPU4PySCF's ALMO-EDA2 on the same 25 systems agrees on electrostatics to
   0.42 kcal/mol MAD; GKS-EDA is ~1.5× faster; `reports/almo_eda2_comparison_2026-11-30/`.)
4. Phosphorothioate vs phosphate ion pairs, and HFIP pairing with each reagent.

## 7. Reproducing the results

### Install

Use Python 3.12 in an isolated environment.

```bash
# CPU only
python -m pip install -r requirements-cpu-lock.txt -e '.[test]'
# GPU host (exact pins verified on the test computer)
conda create -p "$PWD/.env" python=3.12 pip -y
.env/bin/python -m pip install -r requirements-gpu-lock.txt -e '.[test]'
source scripts/gpu-env.sh   # exposes the environment's NVIDIA wheel libraries
```

### Basic usage

```bash
source scripts/gpu-env.sh
.env/bin/eda-gpu singlepoint examples/water.xyz --metadata examples/water.json --backend cpu --output runs/water_sp
.env/bin/eda-gpu optimize examples/water_dimer.xyz --metadata examples/water_dimer.json --backend gpu --output runs/dimer_gpu
.env/bin/eda-gpu eda examples/water_dimer.xyz --metadata examples/water_dimer.json --backend gpu --output runs/gks_dimer
.env/bin/eda-gpu eda examples/water_dimer.xyz --metadata examples/water_dimer.json --backend gpu \
  --xc pbe0 --solvent cpcm --desol-convention xeda --output runs/gks_sol_dimer
.env/bin/python -m pytest -q
```

- Output directories must be new, so existing work is never overwritten.
- A failed calculation still writes `result.json` with the error and returns nonzero.
- Metadata needs identity, protonation, integer charge, spin (Nα − Nβ) and a complete fragment partition. Atom indices
  are zero-based.
- Energies are in hartree, gradients in hartree/bohr, coordinates in ångström.

### HPLC pipeline (bases example)

```bash
runs/queue_hplc_patch_bases.full.sh   # xTB pre-opt, DFT opt, GKS-EDA(sol), xTB screen, nonpolar term, analysis
.env/bin/python scripts/analyze_hplc.py runs/hplc_patch_bases_cpcm_def2svp --output runs/hplc_patch_bases_cpcm_def2svp/analysis.json
.env/bin/python scripts/compare_base_retention.py runs/hplc_patch_bases_cpcm_def2svp \
  --data examples/hplc/maurer2025_fig9_ntp.csv --seeds examples/hplc/patch_bases --output base_retention.json
.env/bin/python scripts/fit_patch_retention.py --cases <cases.json> --data examples/hplc/donegan2022_table4.csv --output fit.json
```

### Monitoring and computing limits

```bash
.env/bin/eda-gpu monitor runs/my-calculation   # live SCF cycles, optimization steps, cooldowns, EDA terms
.env/bin/eda-gpu status runs/my-calculation    # one snapshot; --json for machine-readable output
```

Defaults: 16 threads, 50 % workload pacing, GPU cooldown 75 → 65 °C, CPU cooldown 85 → 75 °C. All are configurable
(`--threads`, `--compute-duty-cycle`, `--gpu-temperature-limit`, `--cpu-temperature-limit`; 0 disables a guard).
GPU power and clocks are never changed automatically. An optional temporary CPU frequency cap is in
`scripts/cpu_frequency_cap.py`.

## 8. Appendix

- **Result flags.** Gas-phase results report `scientifically_validated: true`; solvated results report `false` (§3.3).
  `full_eda_available` stays false until a matched-settings XEDA run exists.
- **`eda-prepare`** is an older partial CPU calculation (frozen electrostatics and correlation only). Use `eda`.
- **Tiny systems** run slower on the GPU (water dimer: 24 s GPU vs 3 s CPU).
- **Tryptamine–water details:** neutral M06-2X and radical-cation U-M06-2X, aug-cc-pVDZ, counterpoise; closure
  8.5 × 10⁻¹¹ Eh. Geometry seed: `examples/tryptamine_water/constructed_bridge.xyz`. Archive:
  `reports/tryptamine_neutral_gpu_2026-10-11/`.
- **Attribution.** Results carry the note "If EDA_GPU has benefited your research, please support us by citing this
  project and the GKS-EDA publications below."

## References

Please cite [this project](https://github.com/zyliu-OU/EDA_GPU) with the commit used, the GKS-EDA papers (1–4), and
the software, functional and basis-set papers relevant to your calculation.

**GKS-EDA and the reference program**
1. Su, P.; Li, H. *J. Chem. Phys.* **131**, 014102 (2009). [10.1063/1.3159673](https://doi.org/10.1063/1.3159673). Orbital intermediates.
2. Su, P.; Jiang, Z.; Chen, Z.; Wu, W. *J. Phys. Chem. A* **118**, 2531 (2014). [10.1021/jp500405s](https://doi.org/10.1021/jp500405s). Original GKS-EDA.
3. Su, P.; Tang, Z.; Wu, W. *WIREs Comput. Mol. Sci.* **10**, e1460 (2020). [10.1002/wcms.1460](https://doi.org/10.1002/wcms.1460). GKS-EDA review, incl. GKS-EDA(sol).
4. Tang, Z.; Song, Y.; Zhang, S.; Wang, W.; Xu, Y.; Wu, D.; Wu, W.; Su, P. *J. Comput. Chem.* **42**, 2341 (2021). [10.1002/jcc.26765](https://doi.org/10.1002/jcc.26765). XEDA program.
5. Su, P.; Liu, H.; Wu, W. *J. Chem. Phys.* **137**, 034111 (2012). [10.1063/1.4736533](https://doi.org/10.1063/1.4736533). EDA-PCM; desolvation definition.
6. Horn, P. R.; Mao, Y.; Head-Gordon, M. *Phys. Chem. Chem. Phys.* **18**, 23067 (2016). [10.1039/C6CP03784D](https://doi.org/10.1039/C6CP03784D). ALMO-EDA2 (the method in GPU4PySCF's EDA).

XEDA resources: [documentation](https://xmvb.xmu.edu.cn/docs/xeda/),
[XEDA II manual](https://xmvb.xmu.edu.cn/docs/xeda/_downloads/415e0f39b016129f5cf2eb24dfe28b4f/XEDA_II_en.pdf),
[GAMESS XEDA manual](https://xmvb.xmu.edu.cn/docs/xeda/_downloads/222e6e0bd8ccfe3ce8fe39d17fc3eef3/XEDA_gms.pdf).
Equation provenance: [source audit](docs/EDA_SOURCE_AUDIT_2026-10-11.md), [specification](docs/GKS_EDA_SPEC.md).

**Benchmarks**

7. Liu, Z.; Trindle, C. O.; Gu, Q.; Wu, W.; Su, P. *Phys. Chem. Chem. Phys.* **19**, 25260 (2017). [10.1039/C7CP03491A](https://doi.org/10.1039/C7CP03491A). Tryptamine–water.
8. Shen, D.; Su, P.; Wu, W. *Phys. Chem. Chem. Phys.* **20**, 26126 (2018). [10.1039/C8CP05358H](https://doi.org/10.1039/C8CP05358H). Halogen bonds, gas and solvent.

**Software**

9. Sun, Q. et al. *WIREs Comput. Mol. Sci.* **8**, e1340 (2018). [10.1002/wcms.1340](https://doi.org/10.1002/wcms.1340). PySCF.
10. Sun, Q. et al. *J. Chem. Phys.* **153**, 024109 (2020). [10.1063/5.0006074](https://doi.org/10.1063/5.0006074). PySCF developments ([how to cite](https://pyscf.org/about.html#how-to-cite)).
11. Sun, Q. *J. Comput. Chem.* **36**, 1664 (2015). [10.1002/jcc.23981](https://doi.org/10.1002/jcc.23981). Libcint.
12. Li, R.; Sun, Q.; Zhang, X.; Chan, G. K.-L. [arXiv:2407.09700](https://arxiv.org/abs/2407.09700) (2024). GPU4PySCF.
13. Wu, X. et al. [arXiv:2404.09452](https://arxiv.org/abs/2404.09452) (2024). GPU4PySCF enhancements.
14. Wang, L.-P.; Song, C. *J. Chem. Phys.* **144**, 214108 (2016). [10.1063/1.4952956](https://doi.org/10.1063/1.4952956). geomeTRIC.
15. Lehtola, S. et al. *SoftwareX* **7**, 1 (2018). [10.1016/j.softx.2017.11.002](https://doi.org/10.1016/j.softx.2017.11.002). Libxc.
16. Harris, C. R. et al. *Nature* **585**, 357 (2020). [10.1038/s41586-020-2649-2](https://doi.org/10.1038/s41586-020-2649-2). NumPy.
17. Virtanen, P. et al. *Nat. Methods* **17**, 261 (2020). [10.1038/s41592-019-0686-2](https://doi.org/10.1038/s41592-019-0686-2). SciPy.
18. Smith, D. G. A. et al. *J. Chem. Phys.* **152**, 184108 (2020). [10.1063/5.0006002](https://doi.org/10.1063/5.0006002). Psi4 (cross-check).
19. Bannwarth, C.; Ehlert, S.; Grimme, S. *J. Chem. Theory Comput.* **15**, 1652 (2019). [10.1021/acs.jctc.8b01176](https://doi.org/10.1021/acs.jctc.8b01176). GFN2-xTB.
20. Ehlert, S. et al. *J. Chem. Theory Comput.* **17**, 4250 (2021). [10.1021/acs.jctc.1c00471](https://doi.org/10.1021/acs.jctc.1c00471). ALPB solvation.

Also used: [CuPy](https://cupy.dev/), [CUDA](https://docs.nvidia.com/cuda/), [RDKit](https://www.rdkit.org/) (optional
seed), h5py, NetworkX, threadpoolctl, pytest. Exact versions are in the lock files and each result.

**Functionals, basis sets and counterpoise**

21. Boys, S. F.; Bernardi, F. *Mol. Phys.* **19**, 553 (1970). [10.1080/00268977000101561](https://doi.org/10.1080/00268977000101561). Counterpoise.
22. Becke, A. D. *J. Chem. Phys.* **98**, 5648 (1993). [10.1063/1.464913](https://doi.org/10.1063/1.464913). B3LYP.
23. Stephens, P. J. et al. *J. Phys. Chem.* **98**, 11623 (1994). [10.1021/j100096a001](https://doi.org/10.1021/j100096a001). B3LYP.
24. Becke, A. D. *Phys. Rev. A* **38**, 3098 (1988). [10.1103/PhysRevA.38.3098](https://doi.org/10.1103/PhysRevA.38.3098). B88 exchange.
25. Lee, C.; Yang, W.; Parr, R. G. *Phys. Rev. B* **37**, 785 (1988). [10.1103/PhysRevB.37.785](https://doi.org/10.1103/PhysRevB.37.785). LYP.
26. Vosko, S. H.; Wilk, L.; Nusair, M. *Can. J. Phys.* **58**, 1200 (1980). [10.1139/p80-159](https://doi.org/10.1139/p80-159). VWN.
27. Perdew, J. P.; Burke, K.; Ernzerhof, M. *Phys. Rev. Lett.* **77**, 3865 (1996). [10.1103/PhysRevLett.77.3865](https://doi.org/10.1103/PhysRevLett.77.3865). PBE.
28. Adamo, C.; Barone, V. *J. Chem. Phys.* **110**, 6158 (1999). [10.1063/1.478522](https://doi.org/10.1063/1.478522). PBE0.
29. Ernzerhof, M.; Scuseria, G. E. *J. Chem. Phys.* **110**, 5029 (1999). [10.1063/1.478401](https://doi.org/10.1063/1.478401). PBE0.
30. Zhao, Y.; Truhlar, D. G. *Theor. Chem. Acc.* **120**, 215 (2008). [10.1007/s00214-007-0310-x](https://doi.org/10.1007/s00214-007-0310-x). M06-2X.
31. Weigend, F.; Ahlrichs, R. *Phys. Chem. Chem. Phys.* **7**, 3297 (2005). [10.1039/B508541A](https://doi.org/10.1039/B508541A). def2-SVP.
32. Weigend, F. *Phys. Chem. Chem. Phys.* **4**, 4285 (2002). [10.1039/B204199P](https://doi.org/10.1039/B204199P). JK-fitting bases.
33. Weigend, F. *J. Comput. Chem.* **29**, 167 (2008). [10.1002/jcc.20702](https://doi.org/10.1002/jcc.20702). def2-universal-jkfit.
34. Dunning, T. H., Jr. *J. Chem. Phys.* **90**, 1007 (1989). [10.1063/1.456153](https://doi.org/10.1063/1.456153). cc-pVDZ.
35. Kendall, R. A.; Dunning, T. H., Jr.; Harrison, R. J. *J. Chem. Phys.* **96**, 6796 (1992). [10.1063/1.462569](https://doi.org/10.1063/1.462569). aug-cc-pVDZ.
36. Hehre, W. J.; Ditchfield, R.; Pople, J. A. *J. Chem. Phys.* **56**, 2257 (1972). [10.1063/1.1677527](https://doi.org/10.1063/1.1677527). 6-31G.
37. Hariharan, P. C.; Pople, J. A. *Theor. Chim. Acta* **28**, 213 (1973). [10.1007/BF00533485](https://doi.org/10.1007/BF00533485). 6-31G*.

**HPLC retention data and solvation**

38. Donegan, M.; Nguyen, J. M.; Gilar, M. *J. Chromatogr. A* **1666**, 462860 (2022). [10.1016/j.chroma.2022.462860](https://doi.org/10.1016/j.chroma.2022.462860). Reagent elution data (§4.3).
39. Maurer, J.; Malburet, C.; François-Heude, M.; Guillarme, D. *J. Chromatogr. A* **1740**, 465574 (2025). [10.1016/j.chroma.2024.465574](https://doi.org/10.1016/j.chroma.2024.465574). Large RNA; nucleotide retention (§4.4).
40. Sturm, M.; Quinten, S.; Huber, C. G.; Kohlbacher, O. *Nucleic Acids Res.* **35**, 4195 (2007). [10.1093/nar/gkm338](https://doi.org/10.1093/nar/gkm338). Per-base oligonucleotide contributions.
41. Gilar, M. et al. *J. Chromatogr. A* **958**, 167 (2002). [10.1016/S0021-9673(02)00306-0](https://doi.org/10.1016/S0021-9673(02)00306-0). Oligonucleotide retention coefficients.
42. Marenich, A. V.; Cramer, C. J.; Truhlar, D. G. *J. Phys. Chem. B* **113**, 6378 (2009). [10.1021/jp810292n](https://doi.org/10.1021/jp810292n). SMD-CDS.

## License and terms

Source code: [Apache License 2.0](LICENSE). Reports, documentation and figures (`reports/`, `docs/`, this README):
[CC BY 4.0](reports/LICENSE). See [NOTICE](NOTICE).

GKS-EDA and GKS-EDA(sol) were developed by Peifeng Su and co-workers. EDA_GPU is an independent implementation written
from the published papers and contains no XEDA or GAMESS code. Values transcribed from papers and manuals (for example
in `examples/hplc/` and `references/`) stay under their sources' terms; full-text papers are not redistributed.
Dependencies keep their own licenses.
