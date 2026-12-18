set -eu
root=$PWD
cd "$TMPDIR"
tar -xJf "$root/scripts/cap-inputs.tar.xz"
sha256sum center.txt chart.txt "$root/scripts/jets.hpp" "$root/scripts/check-weight.cpp"
/usr/bin/g++ -std=c++17 -O3 -Wall -fopenmp -ffp-contract=off -fno-fast-math "$root/scripts/check-weight.cpp" -lgmpxx -lgmp -o weight
export OMP_NUM_THREADS=4
./weight
