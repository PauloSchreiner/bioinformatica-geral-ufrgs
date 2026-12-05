#!/usr/bin/env bash
set -euo pipefail

REC=prep/1mi3_receptor.pdbqt
BOX=prep/1mi3_receptor.box.txt
EXH=32
CPU=4

for sf in vina vinardo; do            # as 2 funcoes de escore
  for mode in rigid flex; do          # ligante rigido e flexivel
    for seed in 1 2 3 4 5; do         # 5 repeticoes
      tag="${sf}_${mode}_seed${seed}"
      echo ">>> $tag"
      /usr/bin/time -f "tempo: %e s" vina \
        --receptor "$REC" \
        --ligand "prep/1mi3_ligand_${mode}.pdbqt" \
        --config "$BOX" \
        --scoring "$sf" \
        --exhaustiveness $EXH \
        --num_modes 20 \
        --seed $seed \
        --cpu $CPU \
        --out "docking/out/${tag}.pdbqt" \
        2>&1 | tee "docking/logs/${tag}.log"
    done
  done
done
