#!/bin/bash
# Usage: ./weak_scaling.sh [MAX_PROCS] [TRIALS] [MIN_M] [MAX_M]
# Weak scaling: for each particles-per-rank M (fixed), total N = M * P.
#   procs:          2, 4, 8, ... up to MAX_PROCS
#   particles/rank: MIN_M, 2*MIN_M, 
#                   up to MAX_M

SRC=R3BP.cpp
EXE=./R3BP
MAX_PROCS=${1:-$(nproc)}
TRIALS=${2:-3}
MIN_M=${3:-500}
MAX_M=${4:-2000}
OUT=weak_scaling.csv

mpicc -O0 -o $EXE $SRC || { echo "Compile failed"; exit 1; }

PROCS=()
MS=()

for ((p=2; p<=MAX_PROCS; p*=2)); do PROCS+=($p); done
for ((m=MIN_M; m<=MAX_M; m*=2)); do MS+=($m); done

echo "procs, particles_per_rank, particles_total, trial, time_sec" > $OUT

for M in "${MS[@]}"; do
    for P in "${PROCS[@]}"; do
        N=$((M * P))
        for ((t=1; t<=TRIALS; t++)); do
            START=$(date +%s.%N)
            mpirun -np $P $EXE $N > /dev/null 2>&1
            END=$(date +%s.%N)
            ELAPSED=$(echo "$END - $START" | bc -l)
            echo "$P,$M,$N,$t,$ELAPSED" | tee -a $OUT
        done
    done
done