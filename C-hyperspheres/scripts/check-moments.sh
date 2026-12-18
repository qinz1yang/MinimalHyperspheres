set -eu
root=$PWD
cd "$TMPDIR"
tar -xJf "$root/scripts/cap-inputs.tar.xz"
sha256sum center.txt chart.txt "$root/scripts/"{jets.hpp,geometry.hpp,lift.hpp,check-moments.cpp}
/usr/bin/g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math -fopenmp -Wall "$root/scripts/check-moments.cpp" -lgmpxx -lgmp -o moments
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-32}
./moments
