#!/bin/bash
# Usage: ./strong_scaling.sh [MAX_PROCS] [TRIALS] [MIN_N] [MAX_N]
# Strong scaling: for each total particle count N (fixed), vary ranks.
#   procs:     2, 4, 8, ... up to MAX_PROCS
#   particles: MIN_N, 2 * MIN_N
#              up to MAX_N (total)

SRC=R3BP.cpp
EXE=./R3BP
MAX_PROCS=${1:-$(nproc)}
TRIALS=${2:-3}
MIN_N=${3:-1000}
MAX_N=${4:-10000}
OUT=strong_scaling.csv

mpicc -O0 -o $EXE $SRC || { echo "Compile failed"; exit 1; }

PROCS=()
NS=()

for ((p=2; p<=MAX_PROCS; p*=2)); do PROCS+=($p); done
for ((n=MIN_N; n<=MAX_N; n*=2)); do NS+=($n); done

echo "procs, particles, trial, time_sec" > $OUT

for N in "${NS[@]}"; do
    for P in "${PROCS[@]}"; do
        for ((t=1; t<=TRIALS; t++)); do
            START=$(date +%s.%N)
            mpirun -np $P $EXE $N > /dev/null 2>&1
            END=$(date +%s.%N)
            ELAPSED=$(echo "$END - $START" | bc -l)
            echo "$P,$N,$t,$ELAPSED" | tee -a $OUT
        done
    done
done