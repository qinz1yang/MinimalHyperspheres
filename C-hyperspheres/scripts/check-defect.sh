set -eu
root=$PWD
cd "$TMPDIR"
tar -xJf "$root/scripts/cap-inputs.tar.xz"
sha256sum center.txt "$root/scripts/check-defect.cpp" "$root/scripts/bound-defect.py"
/usr/bin/g++ -std=c++17 -O3 -Wall -fopenmp "$root/scripts/check-defect.cpp" -lgmpxx -lgmp -o check
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
./check center.txt 0 23 > grid
sha256sum grid
python3 -IB "$root/scripts/bound-defect.py" center.txt grid > result
sha256sum result
cat result
