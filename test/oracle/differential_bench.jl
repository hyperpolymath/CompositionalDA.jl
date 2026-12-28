# SPDX-License-Identifier: MPL-2.0
# SPDX-FileCopyrightText: 2026 Jonathan D.A. Jewell (hyperpolymath) <j.d.a.jewell@open.ac.uk>
#
# Differential bench: native methods against the pinned Bioconductor references
# on generated datasets from the six calibration-pilot regimes. The fixed-data
# oracles (runoracle.jl, ancombc_oracle.jl) cover three tables; this covers
# inputs nobody has looked at.
#
# Run: REFERENCE_PACKAGE=ANCOMBC julia --project=test/oracle \
#          test/oracle/differential_bench.jl OUTPUT.csv
# REFERENCE_PACKAGE is ALDEx2 or ANCOMBC. BENCH_REPLICATES (default 4) sets
# datasets per regime. ANCOMBC_ESTIMATOR_SOURCE and ALDEX2_REPAIR_DIR load the
# same pinned repairs as the fixed-data oracles.
#
# Rules fixed before any result was seen:
# * ANCOM-BC: the tolerances of ancombc_oracle.jl, unchanged.
# * ALDEx2: the rule of runoracle.jl (SLACK x R's seed-to-seed distance + FLOOR).
# * A reference fit that hits its iteration cap is not compared.
# * Refusals are recorded. A regime with fewer than half its datasets compared
#   fails, so that refusals cannot turn into a silent pass.
# * Disagreement on which features have q <= 0.05 is reported, not gated.

using CompositionalDA, DataFrames, RCall, Statistics, Test
include(joinpath(@__DIR__, "..", "..", "benchmark", "calibration_pilot.jl"))

const PACKAGE = ENV["REFERENCE_PACKAGE"]
PACKAGE in ("ALDEx2", "ANCOMBC") || error("REFERENCE_PACKAGE must be ALDEx2 or ANCOMBC")
const REPLICATES = parse(Int, get(ENV, "BENCH_REPLICATES", "4"))
REPLICATES >= 1 || error("BENCH_REPLICATES must be at least 1")
const SEED_BASE = 20261228

if PACKAGE == "ANCOMBC" && haskey(ENV, "ANCOMBC_ESTIMATOR_SOURCE")
    estimator_source = ENV["ANCOMBC_ESTIMATOR_SOURCE"]
    @rput estimator_source
    R"""
    estimator_environment <- new.env(parent=asNamespace("ANCOMBC"))
    sys.source(estimator_source, envir=estimator_environment)
    assignInNamespace(".bias_em", estimator_environment$.bias_em, ns="ANCOMBC")
    """
end
if PACKAGE == "ALDEx2" && haskey(ENV, "ALDEX2_REPAIR_DIR")
    repair_dir = ENV["ALDEX2_REPAIR_DIR"]
    @rput repair_dir
    R"""
    repair_environment <- new.env(parent=asNamespace("ALDEx2"))
    sys.source(file.path(repair_dir,"stats.fast.R"),envir=repair_environment)
    sys.source(file.path(repair_dir,"clr_ttest.r"),envir=repair_environment)
    for (symbol in c("t.fast","wilcox.fast","aldex.ttest"))
        assignInNamespace(symbol,repair_environment[[symbol]],ns="ALDEx2")
    """
end

const ANCOMBC_TOLERANCE = (effect=0.05, se=0.02, pvalue=0.02, qvalue=0.02)
const ALDEX_FLOOR = (effect=0.05, pvalue=0.01, qvalue=0.01, wi_pvalue=0.01,
                     wi_qvalue=0.01, diff_btw=0.05, diff_win=0.05, rab_all=0.05)
const ALDEX_SLACK = 2.0
const MC = 512
const MAX_ITERATIONS = 20000

"Rows of `reference` in the feature order of `native`; the sets must match."
function aligned(native, reference)
    Set(native.table.feature) == Set(reference.table.feature) || return nothing
    return reference.table[Int.(indexin(native.table.feature, reference.table.feature)), :]
end

calls(table) = Set(table.feature[table.qvalue .<= 0.05])

"Run `f`; a refusal by either implementation is a result, not a crash."
function attempt(f)
    try
        return f(), ""
    catch error
        error isa Union{CompositionError, RCall.REvalError} || rethrow()
        return nothing, replace(first(split(sprint(showerror, error), '\n')), ',' => ';')
    end
end

function converged_ancombc(x, f, g)
    R"""
    loadNamespace("ANCOMBC")
    bench_fits <- list()
    trace(".bias_em", where=asNamespace("ANCOMBC"), print=FALSE,
        exit=quote({
            .GlobalEnv$bench_fits[[length(.GlobalEnv$bench_fits)+1L]] <-
                c(iterations=iterNum, residual=epsilon)
        }))
    """
    reference, reason = try
        attempt(() -> ancombc_reference(x, f, g; structural_zeros=false,
            max_iterations=MAX_ITERATIONS))
    finally
        R"untrace('.bias_em', where=asNamespace('ANCOMBC'))"
    end
    reference === nothing && return nothing, reason
    converged = rcopy(Bool, R"""length(bench_fits) > 0 && all(vapply(bench_fits,
        function(d) d[['iterations']] < 20000 && d[['residual']] <= 1e-7, TRUE))""")
    return converged ? (reference, "") : (nothing, "reference did not converge")
end

"Return (status, failing columns, largest gaps, calls differ) for one dataset."
function compare(x, f, g, seed)
    native, native_reason = attempt(() -> PACKAGE == "ANCOMBC" ?
        ancombc(x, f, g; structural_zeros=false) : aldex2(x, f, g; mc_samples=MC, seed=1))
    if PACKAGE == "ANCOMBC"
        reference, reason = converged_ancombc(x, f, g)
    else
        reference, reason = attempt(() -> aldex2_reference(x, f, g; mc_samples=MC, seed=1))
    end
    if native === nothing || reference === nothing
        return ("not_compared: native=[$native_reason] reference=[$reason]", "", "", false)
    end
    other = aligned(native, reference)
    other === nothing && return ("compared", "feature_set", "", false)
    gap(c) = maximum(abs.(native.table[!, c] .- other[!, c]))
    if PACKAGE == "ANCOMBC"
        columns = keys(ANCOMBC_TOLERANCE)
        limit = c -> ANCOMBC_TOLERANCE[c]
    else
        second = aligned(native, aldex2_reference(x, f, g; mc_samples=MC, seed=2))
        columns = keys(ALDEX_FLOOR)
        limit = c -> ALDEX_SLACK * maximum(abs.(second[!, c] .- other[!, c])) + ALDEX_FLOOR[c]
    end
    gaps = [(c, gap(c), limit(c)) for c in columns]
    # `!(value <= bound)` so that a NaN gap fails.
    failed = join((string(c) for (c, value, bound) in gaps if !(value <= bound)), ';')
    detail = join(("$c=$value/$bound" for (c, value, bound) in gaps), ';')
    return ("compared", failed, detail, calls(native.table) != calls(other))
end

function run_bench(destination)
    println("reference: ", PACKAGE, " ",
        rcopy(String, reval("as.character(packageVersion('$PACKAGE'))")))
    open(destination, "w") do io
        println(io, "regime,replicate,seed,status,failed_columns,gap_over_bound,calls_differ")
        @testset "differential bench: $PACKAGE" begin
            for (index, regime) in enumerate(REGIMES)
                compared = 0
                @testset "$(regime.name)" begin
                    for replicate in 1:REPLICATES
                        seed = SEED_BASE + 10000index + replicate
                        x, f, g, _ = simulate(regime, seed)
                        status, failed, detail, differ = compare(x, f, g, seed)
                        println(io, join((regime.name, replicate, seed, status, failed, detail, differ), ','))
                        flush(io)
                        startswith(status, "compared") || continue
                        compared += 1
                        isempty(failed) || println("DISAGREE $(regime.name) seed=$seed $detail")
                        @test isempty(failed)
                    end
                    println(regime.name, ": compared ", compared, "/", REPLICATES)
                    @test 2compared >= REPLICATES
                end
            end
        end
    end
end

run_bench(only(ARGS))
