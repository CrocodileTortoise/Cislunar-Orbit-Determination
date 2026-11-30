#!/bin/bash
# Usage: ./strong_scaling.sh [MAX_PROCS] [TRIALS] [MIN_N] [MAX_N]

EXE=./R3BP_hybrid
MAX_PROCS=${1:-6}      
TRIALS=${2:-3}
MIN_N=${3:-1000}
MAX_N=${4:-60000}      
OUT=strong_scaling.csv


PROCS=()
NS=()

for ((p=1; p<=MAX_PROCS; p*=2)); do PROCS+=($p); done
for ((n=MIN_N; n<=MAX_N; n*=2)); do NS+=($n); done

echo "procs, particles, trial, time_sec" > $OUT

for N in "${NS[@]}"; do
    for P in "${PROCS[@]}"; do
        for ((t=1; t<=TRIALS; t++)); do
            START=$(date +%s.%N)
            
            export OMP_NUM_THREADS=$(( 6 / P )) 
            
            mpirun -np $P $EXE $N > /dev/null 2>&1
            
            END=$(date +%s.%N)
            ELAPSED=$(echo "$END - $START" | bc -l)
            echo "$P,$N,$t,$ELAPSED" | tee -a $OUT
        done
    done
done