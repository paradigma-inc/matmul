#!/bin/bash
# Reproduces the rank-313 scheme over Q for 7x7x9 from the rank-313 scheme over GF(2):
#   prep -> mod8 (joint lift to Z/8) -> hensel (2-adic lifting and rational reconstruction) -> checks.
# Usage: lift/reproduce.sh WORKDIR        (run from the repository root; WORKDIR is created)
# Needs: Linux on x86-64 with AVX2 (the build uses -march=x86-64-v3), bash, gcc >= 11 with OpenMP, python3 with
#   numpy, and the M4RI library, tag release-20240729 or later (tested with release 20250128). If M4RI is not in the default compiler paths, set M4RI_PREFIX to its install prefix.
# Resources: about 20 GB of RAM; about 35 minutes on 16 threads.
# Every stage is skipped if its output already exists, so the script can be run again after an interruption.
set -uo pipefail
W=$1; S=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$W"/bin "$W"/pk "$W"/m8 "$W"/h8
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-$(nproc)}
say() { echo "[$(date -u +%FT%TZ)] $*"; }

say "1. build"
CF="-O3 -march=x86-64-v3 -std=gnu11"
[ -n "${M4RI_PREFIX:-}" ] && CF="$CF -I$M4RI_PREFIX/include -L$M4RI_PREFIX/lib -Wl,-rpath,$M4RI_PREFIX/lib"
[ -x "$W"/bin/mod8 ] || gcc $CF -fopenmp "$S"/lift/mod8.c -o "$W"/bin/mod8 -lm4ri -lm || { echo "mod8 build failed"; exit 3; }
[ -x "$W"/bin/hensel ] || gcc $CF "$S"/lift/hensel.c -o "$W"/bin/hensel -lm4ri -lm || { echo "hensel build failed"; exit 3; }

say "2. prep: pack the GF(2) scheme"
[ -s "$W"/pk/S313.bin ] || python3 "$S"/lift/prep.py --check --json "$S"/7x7x9_m313_Z2.json --out "$W"/pk/S313 || { echo "prep failed: the GF(2) scheme is not valid or could not be packed"; exit 4; }

say "3. mod8: a scheme valid modulo 8"
if [ ! -s "$W"/m8/s8.json ]; then
  rm -rf "$W"/m8.tmp && mkdir -p "$W"/m8.tmp
  "$W"/bin/mod8 "$W"/pk/S313 0 "$W"/m8.tmp > "$W"/m8.tmp/stdout.txt 2> "$W"/m8.tmp/stderr.txt; echo "  mod8 rc=$?"
  rm -rf "$W"/m8 && mv "$W"/m8.tmp "$W"/m8
fi
tail -1 "$W"/m8/stdout.txt | cut -c1-200
if ! tail -1 "$W"/m8/stdout.txt | grep -q '"verdict":"SOLVED_M8"' || ! tail -1 "$W"/m8/stdout.txt | grep -q '"selfcheck":1' || [ ! -s "$W"/m8/s8.json ]; then
  echo "mod8 did not produce a scheme valid modulo 8; last lines of its error output:"; tail -5 "$W"/m8/stderr.txt; exit 5
fi
H=$(sha256sum "$W"/m8/s8.json | cut -c1-64)
echo "  s8.json sha256 $H"
[ "$H" = e2e52c7322f24744593ce64dbd7b0ca085b775934070324d1276feea8e78ec9a ] || { echo "unexpected sha256 for s8.json"; exit 5; }

say "4. hensel: lift from modulo 8 upwards and reconstruct the fractions"
if [ ! -s "$W"/h8/state.bin ]; then
python3 -I -c '
import json, struct, sys, os
d = json.load(open(sys.argv[1]))
vals = [x for f in ("u", "v", "w") for row in d[f] for x in row]
assert d["modulus"] == 8 and all(0 <= x < 8 for x in vals)
with open(sys.argv[2] + ".tmp", "wb") as f:
    f.write(struct.pack("<i", 3)); f.write(struct.pack("<%dQ" % len(vals), *vals))
os.replace(sys.argv[2] + ".tmp", sys.argv[2])' "$W"/m8/s8.json "$W"/h8/state.bin || exit 6
fi
if ! grep -qs '"verdict"' "$W"/h8/log.jsonl; then
  "$W"/bin/hensel "$W"/pk/S313 0 "$W"/h8 --kmax 61 >> "$W"/h8/log.jsonl 2>> "$W"/h8/err.log; echo "  hensel rc=$?"
fi
tail -1 "$W"/h8/log.jsonl | cut -c1-300
C="$W"/h8/candidate_7x7x9_m313_Q.json
[ -s "$C" ] || { echo "no candidate; last lines of the error output of hensel:"; tail -5 "$W"/h8/err.log; exit 7; }
H=$(sha256sum "$C" | cut -c1-64)
echo "  candidate sha256 $H"
[ "$H" = 291f12d53b6b4b233e53667cf7e2e05fd87d3e618304a92ac7ad03ee552f427e ] || { echo "unexpected sha256 for the candidate"; exit 7; }

say "5. checks"
python3 -I "$S"/verify.py "$C" || exit 8
python3 -I -c '
import json, sys
from fractions import Fraction as Fr
a, b = (json.load(open(p)) for p in sys.argv[1:3])
same = all([[Fr(x) for x in r] for r in a[k]] == [[Fr(x) for x in r] for r in b[k]] for k in ("u", "v", "w"))
print("coefficients identical to 7x7x9_m313_Q.json:", same)
sys.exit(0 if same else 9)' "$C" "$S"/7x7x9_m313_Q.json || exit 9
say "done"
