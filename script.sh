#!/bin/bash

module load intel likwid
make 

echo "test code :"
./test

echo "leaderborad"
# ./leaderboard.sh "numactl --cpunodebind=0,1,2,3 --interleave=0,1,2,3 " "likwid-pin -c 0-71 -q "
./leaderboard.sh "" "likwid-pin -c 0-71 -q "
# srun --cpu-freq=2200000-2200000:performance \
#      likwid-pin -c 0-71 -q ./test

# echo "perf code 2000 20000:"
# srun --cpu-freq=2200000-2200000:performance \
#      likwid-pin -c 0-71 -q ./perf 2000 20000

# echo "perf code 20000 2000:"
# srun --cpu-freq=2200000-2200000:performance \
#      likwid-pin -c 0-71 -q ./perf 20000 2000

# echo "perf code 1000 400000:"
# srun --cpu-freq=2200000-2200000:performance \
#      likwid-pin -c 0-71 -q ./perf 1000 400000

make clean



