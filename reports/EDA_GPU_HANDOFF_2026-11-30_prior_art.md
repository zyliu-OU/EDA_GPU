# Prior-art search, 2026-11-30 (web search + local check, no runs)

- GPU4PySCF 1.8.1 (installed) has `gpu4pyscf/properties/eda.py`: a GPU ALMO-EDA2 (Horn/Mao/Head-Gordon; frozen/pol/CT
  with FERF, SCF-MI), gas phase only: no solvent/PCM code in the module. I found no dedicated paper for it; it is a README
  feature. A SEAMM workflow step wraps it (GitHub PR molssi-seamm/interaction_eda_step #1).
- Solvated EDA: ALMO-EDA(solv) (Chem. Sci. 2021, C-PCM; Q-Chem, PCM/SMD) is CPU. No GPU solvated EDA found.
- GKS-EDA: only XEDA (GAMESS / XEDA II, not openly distributed). No other GKS-EDA implementation found except this repo.
  The GitHub repo description is stale ("Tryptamine–water benchmark in progress; external validation pending").
- EDA/DFT for IP-RP oligonucleotide retention: nothing found (chromatography literature only).
- Positioning: first open-source and first GPU GKS-EDA / GKS-EDA(sol); first GPU solvated EDA of any kind (as far as found); the
  XEDA desol convention (solute distortion) documented and reproduced. Not "first GPU EDA" (GPU4PySCF ALMO-EDA2 exists).
- Comparison a reviewer may ask for: our GKS-EDA vs GPU4PySCF ALMO-EDA2 on the same systems (timing and terms).
