#!/usr/bin/env bash


module load intel likwid
make 

# echo "perf code 2000 20000:"
# srun --cpu-freq=2200000-2200000:performance \
#      likwid-pin -c 0-17 -q ./perf 2000 20000

# echo "perf code 20000 2000:"
# srun --cpu-freq=2200000-2200000:performance \
#      likwid-pin -c 0-17 -q ./perf 20000 2000

# echo "perf code 1000 400000:"
# srun --cpu-freq=2200000-2200000:performance \
#      likwid-pin -c 0-17 -q ./perf 1000 400000

# echo "72 threads 4 numa domains :"

# echo "perf code 2000 20000:"
# srun --cpu-freq=2200000-2200000:performance \
#      likwid-pin -c 0-71 -q ./perf 2000 20000

# echo "perf code 20000 2000:"
# srun --cpu-freq=2200000-2200000:performance \
#      likwid-pin -c 0-71 -q ./perf 20000 2000

# echo "perf code 1000 400000:"
# srun --cpu-freq=2200000-2200000:performance \
#      likwid-pin -c 0-71 -q ./perf 1000 400000

# make clean

RESULTS_DIR="scaling_results"
SUMMARY_FILE="$RESULTS_DIR/scaling_1000x400000.txt"
mkdir -p $RESULTS_DIR
echo "Threads,CG_MLUPs,PCG_MLUPs" > $SUMMARY_FILE

y=1000
x=400000

for t in {18,36,54,72}; do
    echo ">>> Running ${y}x${x} with $t threads"

    OUTFILE="${RESULTS_DIR}/threads_${t}.txt"
    OMP_NUM_THREADS=$t likwid-pin -c 0-$(($t-1)) ./perf $y $x &> $OUTFILE

    # Extract performance
    cg=$(grep "Performance CG" $OUTFILE | awk '{print $4}')
    pcg=$(grep "Performance PCG" $OUTFILE | awk '{print $4}')

    echo "$t,$cg,$pcg" >> $SUMMARY_FILE
    echo "Threads=$t → CG=${cg}, PCG=${pcg}"
done

echo ""
echo "Scaling test complete. Results in $SUMMARY_FILE"

make clean