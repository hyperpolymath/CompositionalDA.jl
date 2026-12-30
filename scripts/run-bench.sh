#!/usr/bin/env bash
# SPDX-License-Identifier: MPL-2.0
# Run a Julia bench workload 5 times, emit proven-bench JSON v1 (median ns).
# Usage: scripts/run-bench.sh <out.json>
set -euo pipefail
out="$1"
times=()
for i in 1 2 3 4 5; do
  t0=$(date +%s%N)
  julia --project=benchmark "benchmark/benchmarks.jl" "$(mktemp -d)" >/dev/null
  t1=$(date +%s%N)
  times+=($(( (t1 - t0) )))
done
printf '%s\n' "${times[@]}" | sort -n | awk -v o="$out" -v w="benchmark/benchmarks.jl" '
  { a[NR]=$1 } END {
    median = (NR % 2) ? a[(NR+1)/2] : (a[NR/2]+a[NR/2+1])/2
    printf "{\"bench_schema_version\":1,\"workloads\":{\"%s\":{\"iterations\":%d,\"mean_median_ns\":%d}}}\n", w, NR, median > o
  }'
echo "wrote $out"
