set -eu
root=$PWD
cd "$TMPDIR"
tar -xJf "$root/scripts/cap-inputs.tar.xz"
sha256sum center.txt chart.txt "$root/scripts/"{jets.hpp,geometry.hpp,lift.hpp,check-coefficients.cpp}
/usr/bin/g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math -Wall -Wextra "$root/scripts/check-coefficients.cpp" -lgmpxx -lgmp -o coefficients
./coefficients all
