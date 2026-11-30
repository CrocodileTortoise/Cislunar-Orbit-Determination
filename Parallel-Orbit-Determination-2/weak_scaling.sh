#!/bin/bash
# Usage: ./weak_scaling.sh [MAX_PROCS] [TRIALS] [MIN_M] [MAX_M]

EXE=./R3BP_hybrid
MAX_PROCS=${1:-6}
TRIALS=${2:-3}
MIN_M=${3:-500}
MAX_M=${4:-10000}
OUT=weak_scaling.csv

# REMOVED mpicc line

PROCS=()
MS=()

for ((p=1; p<=MAX_PROCS; p*=2)); do PROCS+=($p); done
for ((m=MIN_M; m<=MAX_M; m*=2)); do MS+=($m); done

echo "procs, particles_per_rank, particles_total, trial, time_sec" > $OUT

for M in "${MS[@]}"; do
    for P in "${PROCS[@]}"; do
        N=$((M * P))
        for ((t=1; t<=TRIALS; t++)); do
            START=$(date +%s.%N)
            
            export OMP_NUM_THREADS=$(( 6 / P )) 
            mpirun -np $P $EXE $N > /dev/null 2>&1
            
            END=$(date +%s.%N)
            ELAPSED=$(echo "$END - $START" | bc -l)
            echo "$P,$M,$N,$t,$ELAPSED" | tee -a $OUT
        done
    done
done