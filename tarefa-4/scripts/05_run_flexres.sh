#!/usr/bin/env bash
set -euo pipefail

SF=vina
EXH=32
CPU=4

for seed in 1 2 3 4 5; do
  tag="${SF}_flexres_seed${seed}"
  echo ">>> $tag"
  /usr/bin/time -f "tempo: %e s" vina \
    --receptor prep/1mi3_receptor_flexres_rigid.pdbqt \
    --flex prep/1mi3_receptor_flexres_flex.pdbqt \
    --ligand prep/1mi3_ligand_flex.pdbqt \
    --config prep/1mi3_receptor_flexres.box.txt \
    --scoring $SF --exhaustiveness $EXH --num_modes 20 --seed $seed --cpu $CPU \
    --out "docking/out/${tag}.pdbqt" \
    2>&1 | tee "docking/logs/${tag}.log"
done
