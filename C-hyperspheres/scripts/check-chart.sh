set -eu
root=$PWD
cd "$TMPDIR"
tar -xJf "$root/scripts/cap-inputs.tar.xz"
sha256sum center.txt chart.txt "$root/scripts/check-chart.cpp"
/usr/bin/g++ -std=c++17 -O3 -Wall -Wextra -fsanitize=undefined -fno-sanitize-recover=all "$root/scripts/check-chart.cpp" -lgmpxx -lgmp -o chart
./chart
