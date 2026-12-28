#!/usr/bin/env bash
set -euo pipefail
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$DIR"
mkdir -p logs

BIN="$DIR/certify_dod_s28_s5_tm3"
trap 'rm -f "$BIN"' EXIT

echo "=== Compiling zero-FMA FE_UPWARD 6D certifier (-O2 -frounding-math -ffp-contract=off -fopenmp) ==="
g++ -O2 -frounding-math -ffp-contract=off -fopenmp certify_dod_s28_s5_tm3.cpp -o "$BIN"
FMA_CNT=$(objdump -d "$BIN" | { grep -iE 'v?fm(add|sub|nadd|nsub)' || true; } | wc -l)
echo "Zero-FMA disassembly audit: FMA_CNT=$FMA_CNT"
test "$FMA_CNT" -eq 0

echo "=== Running standalone zero-dependency exact rational + Q(sqrt(5)) verifier (S0+S1+S5_rad) ==="
python3 -I verify_exact_dod_s28_s5.py

echo "=== Certifying all 10 contiguous zero-gap 6D slabs covering [2.0039, +inf) x C_{Ih} x V_I ==="
date -u
"$BIN" 2.45 2.60       | tee logs/slab_2.log
"$BIN" 2.60 3.20       | tee logs/slab_3.log
"$BIN" --tail 6.50     | tee logs/slab_9.log
"$BIN" 3.70 4.30       | tee logs/slab_5.log
"$BIN" 2.0039 2.30     | tee logs/slab_0.log
"$BIN" 3.20 3.70       | tee logs/slab_4.log
"$BIN" 4.30 5.00       | tee logs/slab_6.log
"$BIN" 2.30 2.45       | tee logs/slab_1.log
"$BIN" 5.55 6.50       | tee logs/slab_8.log
"$BIN" 5.00 5.55       | tee logs/slab_7.log

echo "=== Verifying exact rational zero-ULP-gap slab chaining & tree conservation across [0, +inf) ==="
python3 -I verify_shards_dod_s28_s5.py --fresh-replay | tee logs/SLAB_SUMMARY.log
date -u
echo "ALL_10_SLABS_COMPLETE_PASS"
