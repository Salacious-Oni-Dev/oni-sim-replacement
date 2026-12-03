#!/usr/bin/env bash
# GCC's static analyzer over the SimDLL, as a QA report. NEVER part of the shipped compile.
#
#   sim/analyze.sh            -> sim/build/analyze/*.sarif, plus a one-line count per rule
#
# -fanalyzer with -fdiagnostics-format=sarif-file runs as this separate script. build.sh is the
# only compile that produces a DLL, and it does not carry -fanalyzer: the analyzer adds minutes,
# and its findings are leads to read, not a gate. mingw GCC 16-win32 writes SARIF; it has no
# html format.
#
# The flags match build.sh's, so the analyzer sees the code the DLL is built from, but -c with
# the object thrown away: nothing this writes can be deployed. Each finding is a lead. A fix
# still names its cause at file:line and goes through the usual build and test gate.
set -euo pipefail
cd "$(dirname "$0")"
OUT=build/analyze
rm -rf "$OUT"
mkdir -p "$OUT"
(
  cd "$OUT"
  x86_64-w64-mingw32-g++ -O3 -march=x86-64-v2 -ffp-contract=off -std=c++26 \
    -DONI_SIM_VERSION_STRING='"analyze"' \
    -fanalyzer -fdiagnostics-format=sarif-file \
    -c -o /dev/null ../../simdll.cpp || true
)
shopt -s nullglob
files=("$OUT"/*.sarif)
if [ ${#files[@]} -eq 0 ]; then
  echo "analyze: no SARIF written (compile failed before the analyzer ran?)" >&2
  exit 1
fi
python3 - "${files[@]}" <<'EOF'
import collections, json, sys
counts = collections.Counter()
for path in sys.argv[1:]:
    with open(path) as f:
        doc = json.load(f)
    for run in doc.get("runs", []):
        for res in run.get("results", []):
            counts[res.get("ruleId", "?")] += 1
total = sum(counts.values())
print("analyze: %d finding(s) in %s" % (total, ", ".join(sys.argv[1:])))
for rule, n in counts.most_common():
    print("  %5d  %s" % (n, rule))
EOF
