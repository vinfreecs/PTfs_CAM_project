#!/bin/bash -l
module load intel likwid
make clean
make 

# # Problem sizes (ny nx)
# SIZES=(
#   "2000 20000"
#   "20000 2000"
#   "1000 400000"
# )

# OUTDIR="likwid_results"
# mkdir -p $OUTDIR

# for sz in "${SIZES[@]}"; do
#     set -- $sz
#     NY=$1
#     NX=$2
#     OUTFILE="$OUTDIR/run_${NY}x${NX}.txt"
#     echo "--- Running NY=$NY NX=$NX ---"
#     OMP_NUM_THREADS=18 likwid-perfctr -C 0-17 -g MEM -m ./perf $NY $NX > "$OUTFILE"
#     echo "Saved: $OUTFILE"
# done

# make clean

# Output folder

# module load intel likwid
# make clean
# make
# RESULTS_DIR="likwid_results"
# mkdir -p $RESULTS_DIR

# # Problem sizes (y x)
# SIZES=("2000 20000" "20000 2000" "1000 400000" "12345 9876")

# # Loop over sizes
# for size in "${SIZES[@]}"; do
#     y=$(echo $size | cut -d' ' -f1)
#     x=$(echo $size | cut -d' ' -f2)

#     echo ">>> Running problem size ${y}x${x} with 18 threads"

#     # Run with likwid-pin and save output
#     OUTFILE="${RESULTS_DIR}/likwid_${y}x${x}.txt"
#     srun --cpu-freq=2200000-2200000:performance \
#           likwid-pin -c 0-17 -q ./perf $y $x &> $OUTFILE

#     echo "Saved results to $OUTFILE"
# done

# make clean



RESULTS_DIR="scaling_results"
SUMMARY_FILE="$RESULTS_DIR/scaling_2000x20000.txt"
mkdir -p $RESULTS_DIR
echo "Threads,CG_MLUPs,PCG_MLUPs" > $SUMMARY_FILE

y=2000
x=20000

for t in {1..72}; do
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