# SPDX-License-Identifier: MPL-2.0
# Task runner (estate standard: just, never Make).

test:
    julia --project=. -e 'using Pkg; Pkg.test()'

instantiate:
    julia --project=. -e 'using Pkg; Pkg.instantiate()'

# Native vs Bioconductor on generated data. Needs R; package is ALDEx2 or ANCOMBC.
bench-differential package output="/tmp/differential.csv":
    julia --project=test/oracle -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'
    REFERENCE_PACKAGE={{package}} julia --project=test/oracle test/oracle/differential_bench.jl {{output}}

# Calibration release gate (no R). Run before Registrator; non-zero means stop.
release-gate output="/tmp/release-gate.csv":
    julia --project=benchmark -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'
    julia --project=benchmark benchmark/release_gate.jl {{output}}
