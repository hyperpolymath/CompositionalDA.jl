# SPDX-License-Identifier: MPL-2.0
# SPDX-FileCopyrightText: 2026 Jonathan D.A. Jewell (hyperpolymath) <j.d.a.jewell@open.ac.uk>
using CompositionalDA, Random

# Reproducible synthetic raw counts: 20 samples by 40 features. This exercises
# the API; it is not external biological evidence or a calibration study.
rng = MersenneTwister(2026)
counts = round.(Int, permutedims(collect(range(1000, 5000; length=40))) .*
    exp.(0.25 .* randn(rng, 20, 40)))
counts[11:20, 1:3] .*= 8
counts[11:20, 4:5] .= max.(1, counts[11:20, 4:5] .÷ 4)
features = ["f$i" for i in axes(counts, 2)]
groups = vcat(fill("control", 10), fill("treated", 10))

aldex = aldex2(counts, features, groups; mc_samples=512, seed=1)
@assert size(aldex.table, 1) == 40
@assert all(0 .<= aldex.table.pvalue .<= 1)
println("ALDEx2: log2 CLR differences and expected within-instance BH values")
show(stdout, MIME("text/plain"), first(aldex.table, 3))

println("\nExperimental ANCOM-BC: a 4/16-sample complete-null pilot made discoveries " *
    "in 19/29 successful fits at q <= 0.05, with three further refusals. " *
    "R agreement does not establish FDR calibration; scientific review remains pending.")
ancom = ancombc(counts, features, groups; prevalence=0.0, structural_zeros=true)
@assert size(ancom.table, 1) == 40
@assert all(0 .<= ancom.table.pvalue .<= 1)
println("Original two-group ANCOM-BC: natural-log effects and separate structural decisions")
show(stdout, MIME("text/plain"), first(ancom.table, 3))
println()
