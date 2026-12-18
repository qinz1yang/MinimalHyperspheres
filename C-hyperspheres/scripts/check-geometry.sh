set -eu
root=$PWD
cd "$TMPDIR"
tar -xJf "$root/scripts/cap-inputs.tar.xz"
sha256sum center.txt chart.txt
python3 -IB "$root/scripts/limit-wall.py" center.txt
python3 -IB "$root/scripts/check-embedding.py" center.txt
