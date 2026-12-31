#!/bin/sh
# All checks: about 6 minutes on 4 cores. Needs python3, g++ with OpenMP and libquadmath.
set -e
cd "$(dirname "$0")"
mkdir -p outputs build
D=data/crease_coefficients.npz
run() { n=$1; shift; "$@" > "outputs/$n.txt" 2>&1 || { cat "outputs/$n.txt"; echo "FAIL $n"; exit 1; }; echo "ok   $n: $(tail -n 1 "outputs/$n.txt")"; }
# --- used in the proof
run export_map     python3 checks/export_map.py $D build/map13.bin 13 1 1 1
g++ -O3 -march=native -fopenmp checks/energy.cpp -o build/energy          # never use -ffast-math
run energy_0.18161 build/energy build/map13.bin 0.18161
run smooth_surface python3 checks/smooth_surface.py $D
# --- second programs
run surface        python3 checks/surface.py $D
run energy_second  python3 checks/energy_second.py $D 0.18 11 1 1 1
run gap_constant   python3 checks/check_gap_constant.py
# --- further checks, not part of the proof
g++ -O2 -march=native -fopenmp checks/unit_test.cpp -o build/unit_test -lquadmath
run unit_test      build/unit_test
for k in 0 1 2 3; do run fd_check_$k python3 checks/fd_check.py $D $k; done
run axis_jump      python3 checks/axis_jump.py $D
run y_mollification python3 checks/y_mollification.py $D
run log_coefficient python3 heuristics/check_log_coefficient.py
echo "ALL CHECKS PASSED"
