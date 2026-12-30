# SPDX-License-Identifier: MPL-2.0
# SPDX-FileCopyrightText: 2026 Jonathan D.A. Jewell (hyperpolymath) <j.d.a.jewell@open.ac.uk>

@testset "ANCOM-BC original two-group model" begin
    @testset "WLS mixture-proportion classes and boundary ties" begin
        uncertainty = CompositionalDA.ancombc_wls([-2., -1, 0, 1, 2], ones(5),
            [-1., 0, 2], [1., 0, 3], [0.2, 0.6, 0.2])
        @test uncertainty.classes == [1, 2, 2, 2, 3]
        @test uncertainty.wls ≈ -2/15
        @test uncertainty.variance ≈ 4/15
        tied = CompositionalDA.ancombc_wls([-1., -1, 0, 1, 1], ones(5),
            [-1., 0, 2], [1., 0, 3], [0.25, 0.5, 0.25])
        @test tied.classes == [2, 2, 2, 3, 3]
        @test tied.wls ≈ -5/7
        @test tied.variance ≈ 2/7
    end
    @testset "equations 6 and 14, known answer and nuisance offsets" begin
        y = [1.0 3 5 7; 3 1 7 5; 2 5 4 9; 4 3 8 5]
        moments = CompositionalDA.ancombc_moments(y, [1, 2], [3, 4])
        @test moments.difference == [1, 2, 0, 1]
        @test moments.variance == [1, 1, 2.5, 2.5]
        @test moments.offsets == zeros(4)
        shifted = CompositionalDA.ancombc_moments(y .+ [10, -4, 12, -2], [1, 2], [3, 4])
        @test shifted.difference == moments.difference .+ 2
        @test shifted.variance == moments.variance
        @test shifted.offsets == [7, -7, 7, -7]
    end
    rng = StableRNG(2026)
    n, d = 20, 40
    base = collect(range(1000, 5000; length = d))
    x = round.(Int, permutedims(base) .* exp.(0.25 .* randn(rng, n, d)))
    x[11:20, 1:3] .*= 8
    x[11:20, 4:5] .= max.(1, x[11:20, 4:5] .÷ 4)
    features = ["f$j" for j in 1:d]
    groups = vcat(fill("a", 10), fill("b", 10))
    result = ancombc(x, features, groups)
    @test all(result.table.qvalue[1:5] .< 0.05)
    @test all(result.table.effect[1:3] .> 0)
    @test all(result.table.effect[4:5] .< 0)
    @test result.provenance.parameters[:iterations] < 1000
    @test result.table == ancombc(x, features, groups).table
    ordinary = ancombc(x, features, groups; conserve=false)
    @test ordinary.table.effect == result.table.effect
    @test all(result.table.se .>= ordinary.table.se)

    @testset "opt-in small-sample correction" begin
        @test result.table == ancombc(x, features, groups; small_sample = false).table
        @test result.provenance.parameters[:small_sample] == false
        corrected = ancombc(x, features, groups; small_sample = true)
        @test corrected.provenance.parameters[:small_sample] == true
        @test corrected.table.effect == result.table.effect
        @test all(corrected.table.se .>= result.table.se)
        @test all(corrected.table.pvalue .>= result.table.pvalue)
        @test all(corrected.table.qvalue[1:5] .< 0.05)
        # Independent recomputation from the counts, one taxon at a time.
        y = log.(x .+ 1.0)
        residual = map((1:10, 11:20)) do rows
            block = y[rows, :]
            offsets = sum(block; dims = 2) ./ d .- sum(block) / length(block)
            centred = block .- offsets
            centred .- sum(centred; dims = 1) ./ length(rows)
        end
        bias_se = sqrt(result.provenance.parameters[:bias_variance])
        for j in 1:d
            u1, u2 = (sum(abs2, residual[g][:, j]) / (10 * 9) for g in 1:2)
            se = sqrt(u1 + u2) + bias_se
            df = (u1 + u2)^2 / (u1^2 / 9 + u2^2 / 9)
            @test corrected.table.se[j] ≈ se
            @test corrected.table.pvalue[j] ≈
                2 * CompositionalDA.ccdf(CompositionalDA.TDist(df), abs(corrected.table.effect[j] / se))
        end
        # Two samples per group is the smallest design and must stay finite.
        smallest = ancombc(x[[1, 2, 11, 12], :], features, ["a", "a", "b", "b"]; small_sample = true)
        @test all(0 .<= smallest.table.pvalue .<= 1)
    end

    perm = reverse(1:d)
    permuted = ancombc(x[:, perm], features[perm], groups)
    @test permuted.table.effect ≈ result.table.effect[perm] atol = 1e-8
    @test permuted.table.qvalue ≈ result.table.qvalue[perm] atol = 1e-8

    # Structural absence is a separate decision, not a fabricated p-value.
    absent = vcat(zeros(Int, 10), fill(200, 10))
    withzero = ancombc(hcat(x, absent, zeros(Int, n)), vcat(features, ["absent_a", "absent_all"]), groups; structural_zeros=true)
    row = withzero.table[end, :]
    @test row.status == "structural_zero"
    @test row.structural_zero_group1 && !row.structural_zero_group2
    @test isnan(row.pvalue) && isnan(row.qvalue) && isnan(row.effect)
    @test withzero.provenance.parameters[:excluded_features] == ["absent_all"]
    @test withzero.table.effect[1:d] == result.table.effect

    @testset "All-structural comparisons need no numerical bias fit" begin
        disjoint = [10 20 0 0; 12 18 0 0; 9 21 0 0;
                    0 0 30 40; 0 0 29 41; 0 0 32 38]
        ids = ["reference_only_1", "reference_only_2", "contrast_only_1", "contrast_only_2"]
        labels = ["a", "a", "a", "b", "b", "b"]
        decisions = ancombc(disjoint, ids, labels; structural_zeros=true)
        @test decisions.table.feature == ids
        @test all(==("structural_zero"), decisions.table.status)
        @test decisions.table.structural_zero_group1 == [false, false, true, true]
        @test decisions.table.structural_zero_group2 == [true, true, false, false]
        for key in (:effect, :se, :statistic, :pvalue, :qvalue)
            @test all(isnan, decisions.table[!, key])
        end
        @test decisions.provenance.parameters[:estimation] == "not_run_all_structural"
        @test decisions.provenance.parameters[:p_adjust] == "not_applicable"
        @test !haskey(decisions.provenance.parameters, :bias)
        permuted = ancombc(disjoint[:, end:-1:1], reverse(ids), labels; structural_zeros=true)
        @test permuted.table.feature == reverse(ids)
        @test permuted.table.structural_zero_group1 == reverse(decisions.table.structural_zero_group1)
        @test_throws CompositionError ancombc(zeros(Int, 6, 4), ids, labels; structural_zeros=true)
        @test_throws CompositionError ancombc(disjoint, ids, labels; structural_zeros=false)
        # A nonempty but unidentifiable numerical family must still refuse.
        @test_throws CompositionError ancombc(hcat(disjoint, ones(Int, 6)),
            vcat(ids, ["shared"]), labels; structural_zeros=true)
    end

    @test_throws CompositionError ancombc(x, features, groups; max_iterations = 1)
    @test_throws ArgumentError ancombc(x, features, groups; pseudocount = NaN)
    @test_throws ArgumentError ancombc(x, features, groups; tolerance = Inf)
    @test_throws CompositionError ancombc(fill(1, 4, 4), ["a", "b", "c", "d"], [1, 1, 2, 2])
    @test_throws CompositionError ancombc(x[:, 1:3], features[1:3], groups)
end
