#!/bin/bash
# Usage: ./serial_benchmark.sh [TRIALS] [MIN_N] [MAX_N]

EXE=./R3BP_serial
TRIALS=${1:-3}
MIN_N=${2:-1000}
MAX_N=${3:-60000}
OUT=serial_baseline.csv

gcc -O3 -march=native -o $EXE R3BP_3.c EnKF_3.c -lm || { echo "Compile failed"; exit 1; }

NS=()
for ((n=MIN_N; n<=MAX_N; n*=2)); do NS+=($n); done

echo "particles, trial, time_sec" > $OUT

for N in "${NS[@]}"; do
    for ((t=1; t<=TRIALS; t++)); do
        START=$(date +%s.%N)

        $EXE $N > /dev/null 2>&1
        
        END=$(date +%s.%N)
        ELAPSED=$(echo "$END - $START" | bc -l)
        
        echo "$N,$t,$ELAPSED" | tee -a $OUT
    done
done