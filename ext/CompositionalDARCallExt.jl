# SPDX-License-Identifier: MPL-2.0
# SPDX-FileCopyrightText: 2026 Jonathan D.A. Jewell (hyperpolymath) <j.d.a.jewell@open.ac.uk>
#
# The R reference backend. It is a transition aid and a test oracle; see
# docs/R-SUNSET.md for when it stops being maintained. Nothing here holds R
# state: every R call runs inside the caller's `runner`, so a host application
# that serialises its single R session (e.g. MetaManifold's `with_r_lock`)
# passes that function in.

module CompositionalDARCallExt

using CompositionalDA
using CompositionalDA: Provenance, DAResult, validate_counts, CompositionError,
                       validate_two_groups, validate_mc, float_count_matrix
using DataFrames
using RCall

"""
    aldex2_reference(counts, features, groups; mc_samples = 128, seed = 1, runner = f -> f())

Run Bioconductor ALDEx2 (`aldex(..., test = "t", effect = TRUE, denom = "all")`)
on the same input as [`CompositionalDA.aldex2`](@ref) and return a `DAResult` with
the same column names. Requires R with the ALDEx2 package installed.
"""
function CompositionalDA.aldex2_reference(counts::AbstractMatrix{<:Integer}, features::AbstractVector,
                                          groups::AbstractVector; mc_samples::Integer = 128,
                                          seed::Integer = 1, runner = f -> f())
    design = validate_two_groups(counts, features, groups)
    validate_mc(mc_samples, seed)
    seed <= typemax(Int32) || throw(ArgumentError("R reference seed must fit Int32"))
    levels = design.levels
    keep = vec(any(>(0), counts; dims = 1))
    count(keep) >= 2 || throw(CompositionError("ALDEx2 needs at least two nonzero features"))
    reads = permutedims(float_count_matrix(counts[:, keep])) # R integers are only 32-bit
    df = runner() do
        @rput reads
        conds = [g == levels[1] ? "0" : "1" for g in design.groups]; lv = ["0", "1"]
        @rput conds lv
        fnames = design.features[keep]; @rput fnames
        R"""
        set.seed($seed)
        reads <- as.data.frame(reads); rownames(reads) <- fnames
        colnames(reads) <- paste0("s", seq_len(ncol(reads)))
        # A character vector, not a factor: ALDEx2 1.42 calls round() on conds,
        # which errors for a factor. It builds its own factor, so the level
        # order is preserved by the explicit 0/1 encoding, even for original
        # numeric labels such as 2 and 10 whose lexical order differs.
        stopifnot(identical(sort(unique(conds)), lv))
        res <- ALDEx2::aldex(reads, conds, mc.samples = $mc_samples,
                             test = "t", effect = TRUE, denom = "all", verbose = FALSE)
        res <- res[fnames, ]
        res$feature <- rownames(res)
        aldex_version <- as.character(packageVersion("ALDEx2"))
        """
        rcopy(DataFrame, R"res"), rcopy(String, R"aldex_version")
    end
    res, ver = df
    # rcopy turns R's dotted column names (we.ep, diff.btw, ...) into underscores.
    table = DataFrame(feature = res[!, "feature"], effect = res[!, "effect"], pvalue = res[!, "we_ep"],
                      qvalue = res[!, "we_eBH"], wi_pvalue = res[!, "wi_ep"], wi_qvalue = res[!, "wi_eBH"],
                      diff_btw = res[!, "diff_btw"], diff_win = res[!, "diff_win"], rab_all = res[!, "rab_all"])
    prov = Provenance(:aldex2, :r_reference; seed, mc_samples, r_package = "ALDEx2 $ver",
                      contrast = "$(levels[2]) vs $(levels[1])", log_base = 2,
                      excluded_all_zero = design.features[.!keep])
    return DAResult(table, prov)
end

function CompositionalDA.ancombc_reference(counts::AbstractMatrix{<:Integer}, features::AbstractVector,
    groups::AbstractVector; prevalence::Real=0.1, pseudocount::Real=1.0, structural_zeros::Bool=false,
    negative_lower_bound::Bool=false, conserve::Bool=true, tolerance::Real=1e-7,
    max_iterations::Integer=20000, runner=f -> f())
    design = validate_two_groups(counts, features, groups)
    0 <= prevalence < 1 || throw(ArgumentError("prevalence must be in [0,1)"))
    isfinite(pseudocount) && pseudocount > 0 || throw(ArgumentError("pseudocount must be finite and positive"))
    isfinite(tolerance) && 0 < tolerance < 1 || throw(ArgumentError("tolerance must be in (0,1)"))
    pseudocount = Float64(pseudocount)
    tolerance = Float64(tolerance)
    isfinite(pseudocount) && pseudocount > 0 || throw(ArgumentError("pseudocount must be representable as a positive finite Float64"))
    0 < tolerance < 1 || throw(ArgumentError("tolerance must be representable as a Float64 strictly between 0 and 1"))
    max_iterations > 0 || throw(ArgumentError("max_iterations must be positive"))
    negative_lower_bound && !structural_zeros && throw(ArgumentError("negative_lower_bound requires structural_zeros"))
    # The native API excludes all-zero features even at prevalence=0. ANCOMBC
    # otherwise retains them and can report a structural decision for them.
    keep = vec(any(>(0), counts; dims=1))
    reads = permutedims(float_count_matrix(counts[:, keep]))
    table, version = runner() do
        fnames = design.features[keep]
        conds = [g == design.levels[1] ? "reference" : "contrast" for g in design.groups]
        @rput reads fnames conds prevalence pseudocount structural_zeros negative_lower_bound conserve tolerance max_iterations
        R"""
        rownames(reads) <- fnames
        colnames(reads) <- paste0("s", seq_len(ncol(reads)))
        # The 2.12.0 generic-matrix input path drops a one-column data.frame
        # to a factor while subsetting samples. An unused identifier column
        # preserves its dimensionality; it is not part of the model formula.
        meta <- data.frame(sample_id=colnames(reads),
                           condition=factor(conds, levels=c("reference", "contrast")),
                           row.names=colnames(reads))
        reference <- ANCOMBC::ancombc(data=reads, aggregate_data=reads,
            meta_data=meta, tax_level=NULL, formula="condition",
            p_adj_method="BH", pseudo=pseudocount, prv_cut=prevalence, lib_cut=0, group="condition",
            struc_zero=structural_zeros, neg_lb=negative_lower_bound, tol=tolerance,
            max_iter=max_iterations, conserve=conserve, global=FALSE, n_cl=1, verbose=FALSE)
        native_shape <- local({
            ref <- reference$res
            ids <- if ("taxon" %in% colnames(ref$lfc)) ref$lfc$taxon else rownames(ref$lfc)
            column <- match("conditioncontrast", colnames(ref$lfc))
            stopifnot(!is.na(column))
            coefficient <- function(frame) {
                stopifnot(nrow(frame) == length(ids), ncol(frame) == ncol(ref$lfc))
                frame_ids <- if ("taxon" %in% colnames(frame)) frame$taxon else rownames(frame)
                stopifnot(identical(as.character(frame_ids), as.character(ids)))
                # ANCOMBC 2.12.0 can rename this same coefficient during its
                # structural-zero update. Accept only that known spelling;
                # never guess another coefficient or silently return NULL.
                expected <- c("conditioncontrast", "structural_zero (condition = contrast)")
                stopifnot(colnames(frame)[column] %in% expected)
                as.numeric(frame[[column]])
            }
            result <- data.frame(feature=ids, effect=coefficient(ref$lfc),
                se=coefficient(ref$se), statistic=coefficient(ref$W),
                pvalue=coefficient(ref$p_val), qvalue=coefficient(ref$q_val),
                status=rep("tested",length(ids)),
                structural_zero_group1=FALSE, structural_zero_group2=FALSE)
            if (structural_zeros) {
                zeros <- reference$zero_ind
                stopifnot(all(c("taxon", "structural_zero (condition = reference)",
                    "structural_zero (condition = contrast)") %in% names(zeros)))
                positions <- match(ids, zeros$taxon)
                stopifnot(!anyNA(positions))
                result$structural_zero_group1 <- zeros[["structural_zero (condition = reference)"]][positions]
                result$structural_zero_group2 <- zeros[["structural_zero (condition = contrast)"]][positions]
                stopifnot(!anyNA(result$structural_zero_group1), !anyNA(result$structural_zero_group2))
                nzero <- as.integer(result$structural_zero_group1) + as.integer(result$structural_zero_group2)
                result$status[nzero == 1] <- "structural_zero"
                result$status[nzero == 2] <- "structural_zero_both"
                # A structural-zero classification is a decision, not a
                # numerical test with p=0. Match the public result contract.
                result[nzero > 0,c("effect","se","statistic","pvalue","qvalue")] <- NaN
            }
            result
        })
        reference_version <- as.character(packageVersion("ANCOMBC"))
        """
        rcopy(DataFrame, R"native_shape"), rcopy(String, R"reference_version")
    end
    return DAResult(table, Provenance(:ancombc, :r_reference;
        r_package="ANCOMBC $version", prevalence, pseudocount, structural_zeros, negative_lower_bound,
        conserve, tolerance, max_iterations,
        contrast="$(design.levels[2]) vs $(design.levels[1])", log_base="e",
        excluded_features=setdiff(design.features,String.(table.feature))))
end

end # module
