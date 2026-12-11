#!/bin/bash
# Dock every ligand in rescreen/ligands_in with Vina 1.2.5, same box/receptor as conf.txt.
# Resumable: skips ligands that already have an output. Stops after BUDGET seconds.
# usage: bash src/21_dock_rescreen.sh BUDGET_SECONDS [EXHAUSTIVENESS]
BUDGET=${1:-540}; EXH=${2:-8}; start=$(date +%s)
for f in rescreen/ligands_in/*.pdbqt; do
  c=$(basename $f .pdbqt); o=rescreen/dock_out/${c}_out.pdbqt
  [ -s "$o" ] && continue
  [ $(( $(date +%s) - start )) -gt $BUDGET ] && break
  /tmp/vinabin/vina --receptor rescreen/receptor/3U9Q_chainA.pdbqt --ligand $f \
    --center_x 8.6956 --center_y -1.6997 --center_z 12.9941 \
    --size_x 44.6349 --size_y 47.7976 --size_z 56.6124 \
    --exhaustiveness $EXH --cpu 2 --seed 42 --num_modes 9 --out $o > rescreen/dock_out/${c}.log 2>&1 || rm -f $o
done
echo "docked: $(ls rescreen/dock_out/*_out.pdbqt 2>/dev/null | wc -l) / $(ls rescreen/ligands_in | wc -l)"
