#!/bin/sh
# Numerical checks of Section 11; not part of the proofs. One to two minutes.
set -e
cd "$(dirname "$0")"
mkdir -p outputs
python3 checks/coil_check.py > outputs/coil_check.txt
python3 checks/zigzag_check.py > outputs/zigzag_check.txt
python3 checks/coil_energy.py > outputs/coil_energy.txt
t=$(mktemp -d)
i=0
for a in "L1 4 2" "L1 4 4" "L1 8 1" "L1 8 2" "L1 8 4" "L2 4 4" "L2 8 4"; do   # independent cases, in parallel
  i=$((i+1)); OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 checks/zigzag_energy.py $a > "$t/$i.txt" &
done
wait
cat "$t"/[1-7].txt > outputs/zigzag_energy.txt
rm -r "$t"
python3 checks/compare_tables.py
