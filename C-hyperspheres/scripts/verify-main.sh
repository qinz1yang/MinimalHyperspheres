set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
cd "$root"
sha256sum -c scripts/verification.sha256
base=$(mktemp -d "${TMPDIR:?Set TMPDIR to node-local storage}/infspheres.XXXXXXXXXX")
trap 'rm -rf -- "$base"' EXIT
for name in budgets link geometry chart defect weight coefficients moments; do
    printf '\n== %s ==\n' "$name"
    mkdir "$base/$name"
    TMPDIR="$base/$name" bash "scripts/check-$name.sh"
done
printf '\nPASS: all certificate processes exited successfully\n'
