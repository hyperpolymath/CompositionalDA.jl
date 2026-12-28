# SPDX-License-Identifier: MPL-2.0
# SPDX-FileCopyrightText: 2026 Jonathan D.A. Jewell (hyperpolymath) <j.d.a.jewell@open.ac.uk>
#
# Release gate: does the native method call too much when the truth is known?
# Needs no R. A non-zero exit means "do not release".
#
# Run: julia --project=benchmark benchmark/release_gate.jl OUTPUT.csv
#
# Criteria fixed before this gate was first run (the earlier 32-replicate pilot
# had already shown an adverse small-unbalanced ANCOM-BC result):
# * 200 datasets per regime, seeds disjoint from the pilot and the bench.
# * Null regimes: fail if the 95% Wilson lower bound on P(any q <= 0.05) > 0.05.
# * sparse_signal: fail if mean FDP minus 1.96 standard errors > 0.05.
# * dense_balanced_signal is a sensitivity regime: reported, never gated.
# * Fewer than half the datasets fitted: fail.
# A pass says no excess was detected in these regimes. It is not a calibration
# certificate.

include("calibration_pilot.jl")

const GATE_REPLICATES = 200
const GATE_SEED_BASE = 20270101
const ALPHA = 0.05

function run_gate(destination)
    failures = String[]
    open(destination, "w") do io
        println(io, "regime,method,fits,replicates,statistic,value,lower_bound,gated,pass")
        for (index, regime) in enumerate(REGIMES), method in (:aldex2, :ancombc)
            any_false = 0
            fdp = Float64[]
            for replicate in 1:GATE_REPLICATES
                seed = GATE_SEED_BASE + 10000index + replicate
                x, features, groups, truth = simulate(regime, seed)
                fitted = try
                    method == :aldex2 ?
                        aldex2(x, features, groups; mc_samples=128, seed=seed + 1_000_000) :
                        ancombc(x, features, groups)
                catch error
                    error isa CompositionError || rethrow()
                    continue
                end
                table = fitted.table
                called = parse.(Int, table.feature[table.qvalue .<= ALPHA])
                false_calls = count(iszero, truth[called])
                any_false += false_calls > 0
                push!(fdp, false_calls / max(length(called), 1))
            end
            fits = length(fdp)
            gated = regime.name != "dense_balanced_signal"
            if regime.signals == 0
                statistic = "p_any_false"
                value = fits == 0 ? NaN : any_false / fits
                lower = first(wilson(any_false, fits))
            else
                statistic = "mean_fdp"
                value = fits == 0 ? NaN : mean(fdp)
                lower = fits < 2 ? NaN : value - 1.96 * std(fdp) / sqrt(fits)
            end
            # `lower <= ALPHA` is false for NaN, so no evidence is not a pass.
            pass = 2fits >= GATE_REPLICATES && lower <= ALPHA
            line = join((regime.name, method, fits, GATE_REPLICATES, statistic, value, lower, gated, pass), ',')
            println(io, line)
            println(line)
            flush(io)
            gated && !pass && push!(failures, "$(regime.name)/$method")
        end
    end
    isempty(failures) && return println("RELEASE GATE PASSED")
    println("RELEASE GATE FAILED: ", join(failures, ", "))
    exit(1)
end

run_gate(only(ARGS))
