set -eu
sha256sum scripts/check-constants.py scripts/check-nonlinear.py
python3 -IB scripts/check-constants.py
python3 -IB scripts/check-nonlinear.py
