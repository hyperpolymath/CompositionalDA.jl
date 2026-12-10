#!/usr/bin/env bash
# SPDX-License-Identifier: MPL-2.0
# Compare a bench run against benches/baseline.json.
# Tolerance 2.0x ratio: shared GitHub runners vary ~1.65x on absolute medians
# across green runs (rsr-template-repo measured 0.44x-1.65x); a ratio gate at
# 2.0x fails only real regressions. Empty baseline => notice, not a failure.
set -euo pipefail
cur="${1:?current.json}"; base="${2:-benches/baseline.json}"
[ -f "$base" ] || { echo "no baseline at $base; skipping (seed on main)"; exit 0; }
jq -e '.workloads | length > 0' "$base" >/dev/null 2>&1 || { echo "baseline empty; skipping"; exit 0; }
jq -e --slurpfile b "$base" '
  .workloads as $c | \$b[0].workloads as $b |
  [($c | keys[]) as \$k | select(\$b[\$k]) |
    {workload: \$k, ratio: (\$c[\$k].mean_median_ns / \$b[\$k].mean_median_ns)}] |
  if length == 0 then true
  else (map(select(.ratio > 2.0)) | if length > 0 then error("regression: \(.)") else true end)
  end' "$cur" && echo "bench OK (within 2.0x of baseline)"
