#!/usr/bin/env bash
# Run from the source root. All generated files stay in a fresh temporary folder.
set -euo pipefail
if [[ $# -lt 1 || $# -gt 2 || ( $# -eq 2 && "$2" != --exact ) ]]; then
  echo 'Usage: bash studies/ppr/clef2018/reproduce.sh . [--exact]' >&2
  exit 2
fi
root=$(cd "$1" && pwd -P)
here=$(cd "$(dirname "$0")" && pwd -P)
(cd "$root" && sha256sum -c "$here/original_inputs.sha256")
scratch=$(mktemp -d)
trap 'rm -rf -- "$scratch"' EXIT
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
cp "$here"/{prepare.py,retained.py,compare.py,summarize.py,verify_cross.py,forward.cpp} "$scratch/"
cd "$scratch"
python3 -ISB prepare.py "$root"
for path in cases.txt independent.cpp intersect.cpp; do
  cmp "$here/$path" "$path"
done
python3 -ISB retained.py "$root"
cmp retained_exact.txt "$here/retained_exact.txt"
for solver in independent forward; do
  g++ -O3 -std=c++17 -fopenmp "$solver.cpp" -lgmpxx -lgmp -o "$solver"
done
./independent <cases.txt >all_approx.txt
./forward <cases.txt >forward.txt
python3 -ISB compare.py >numerical_checks.log
head -n 2 numerical_checks.log
if [[ "${2:-}" == --exact ]]; then
  g++ -O3 -std=c++17 -fopenmp intersect.cpp -lgmpxx -lgmp -o intersect
  ./intersect <cases.txt >all_exact.txt
  LC_ALL=C sort all_exact.txt >rebuilt.sorted
  LC_ALL=C sort "$here/all_exact.txt" >stored.sorted
  cmp rebuilt.sorted stored.sorted
  echo "All 120 regenerated integer rows match the archive."
else
  cp "$here/all_exact.txt" .
  echo "Checking the two numerical runs against stored integer counts."
fi
python3 -ISB verify_cross.py
python3 -ISB summarize.py >integer_checks.log
for path in summary.csv topics.csv leave_one_out.csv; do
  cmp "$here/$path" "$path"
done
echo "PASS. The pooled, per-topic and leave-one-out tables agree."
