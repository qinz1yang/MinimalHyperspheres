set -eu
echo 'd0d8872c92788aed244e0631568af3791f7bad9635f78ff54ff45fcf3316c317  scripts/verification.sha256' | sha256sum -c -
echo '7c000702002989ee42913a41173785faaf598ac80e72bde8e8231e37a4d7f99c  scripts/check-transcript.py' | sha256sum -c -
unset PYTHONOPTIMIZE
export OMP_THREAD_LIMIT=4 SLURM_CPUS_PER_TASK=4
log=$(mktemp "${TMPDIR:?}/infspheres-log.XXXXXXXXXX")
trap 'cat "$log"' EXIT
bash scripts/verify-main.sh >"$log" 2>&1
python3 -IB scripts/check-transcript.py "$log"
