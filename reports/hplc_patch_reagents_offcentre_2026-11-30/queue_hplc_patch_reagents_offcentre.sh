#!/bin/bash
# Option 2 (approved 2026-11-29): off-centre DEA/BA/DBA on the 3-chain C8 patch, same protocol as option 1 (bases).
# Seeds: scripts/build_hplc_patch_offcentre.py --reagents (N lateral r 4.5-9 A, 8 per reagent). xTB screen drops
# placements whose xTB-optimized N moved within 3.0 A of the patch axis; best 2 distinct per reagent -> 6 DFT cases
# (xTB pre-opt + C-PCM M06-2X/def2-SVP opt + GKS-EDA(sol)), then nonpolar + analysis.
# Thermal guards are the run_hplc_stage.py defaults (GPU 80 C, CPU 85 C). Resumable: finished stages are skipped.
cd /home/zyliu/Documents/EDA_GPU
source scripts/gpu-env.sh
echo "$(date -Is) start"
picks() { .env/bin/python -c "
import json; s=json.load(open('$1'))
print(' '.join(v['picked_seeds'][k] for k in range(2) for v in s.values() if len(v['picked_seeds']) > k))"; }
O=runs/hplc_patch_reagents_offcentre_cpcm_def2svp; S=examples/hplc/patch_reagents_offcentre
.env/bin/python scripts/screen_hplc_patch.py $(for r in diethylammonium butylammonium dibutylammonium; do for i in 0 1 2 3 4 5 6 7; do echo $S/patch_${r}_off_$i; done; done) \
    --off-centre 3.0 --pick 2 --output $O/screen
.env/bin/python scripts/run_hplc_stage.py $(picks $O/screen/selection.json) --preopt xtb --maxsteps 300 --output $O
.env/bin/python scripts/nonpolar_hplc.py $O --output $O/nonpolar.json
.env/bin/python scripts/analyze_hplc.py $O --output $O/analysis.json
echo "$(date -Is) queue done"
