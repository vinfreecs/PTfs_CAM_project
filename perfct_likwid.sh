#!/usr/bin/env bash
module load intel likwid

make clean
LIKWID=on CXX=icpx make -j  

SIZES=("2000 20000" "20000 2000" "1000 400000")

echo "Running with CPU cores 0-17, memory bound to NUMA node 0"

for sz in "${SIZES[@]}"; do
  set -- $sz; NY=$1; NX=$2
  OUT="perf_${NY}x${NX}.txt"

  echo
  echo "--- Grid: ${NY} x ${NX} (ny x nx) ---"
  echo "Saving to $OUT"

  srun --cpu-freq=2200000-2200000:performance \
    likwid-perfctr -C 0-17 -g MEM -m ./perf "$NY" "$NX" > "$OUT" 2>&1
done

make clean
