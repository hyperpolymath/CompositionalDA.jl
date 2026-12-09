# SPDX-License-Identifier: MPL-2.0
# SPDX-FileCopyrightText: 2026 Jonathan D.A. Jewell (hyperpolymath) <j.d.a.jewell@open.ac.uk>

@testset "Real ANCOMBC structural-column and decision boundary" begin
    counts, features, groups, _ = mock_dataset()
    ordinary = ancombc_reference(counts,features,groups;
        prevalence=0.0,structural_zeros=true)
    @test all(c -> c in names(ordinary.table),["feature","effect","se","statistic","pvalue","qvalue","status"])
    @test all(isfinite,ordinary.table.pvalue)
    @test all(isfinite,ordinary.table.qvalue)
    @test all(==("tested"),ordinary.table.status)
    # Verify the projected p values against the actual R fit, retaining its
    # column's dimensions/names until the explicit numeric conversion.
    raw = rcopy(Vector{Float64},R"as.numeric(reference$res$p_val[[match('conditioncontrast',names(reference$res$lfc))]])")
    @test ordinary.table.pvalue == raw

    extra = hcat(counts,vcat(zeros(Int,10),fill(200,10)),zeros(Int,20))
    with_zero = ancombc_reference(extra,vcat(features,["structural","all_zero"]),groups;
        prevalence=0.0,structural_zeros=true)
    @test !("all_zero" in with_zero.table.feature)
    @test "all_zero" in with_zero.provenance.parameters[:excluded_features]
    row = only(eachrow(with_zero.table[with_zero.table.feature .== "structural",:]))
    @test row.status == "structural_zero"
    @test row.structural_zero_group1 && !row.structural_zero_group2
    @test all(isnan,(row.effect,row.se,row.statistic,row.pvalue,row.qvalue))
    tested = with_zero.table[with_zero.table.status .== "tested",:]
    @test size(tested,1) == 40
    @test all(isfinite,tested.pvalue)
    @test all(isfinite,tested.qvalue)
end
