<!-- SPDX-License-Identifier: CC-BY-SA-4.0 -->
<!-- SPDX-FileCopyrightText: 2026 Jonathan D.A. Jewell (hyperpolymath) -->

# CompositionalDA.jl

[![Native coverage](https://codecov.io/gh/hyperpolymath/CompositionalDA.jl/graph/badge.svg)](https://codecov.io/gh/hyperpolymath/CompositionalDA.jl)

Native-Julia compositional differential abundance for microbiome count tables.
Methods: ALDEx2 (`src/Methods/ALDEx2.jl`) and the original two-group ANCOM-BC
model (`src/Methods/ANCOMBC.jl`). Multinomial and Dirichlet-multinomial regression
live in a separate package,
[`CompositionalCounts.jl`](https://github.com/hyperpolymath/CompositionalCounts.jl).
It needs no Python and no TensorFlow. R is needed only for the optional reference
backend.

> **Status: v0.1.0, submitted to the General registry; registration held, not yet registered, no tag or release.** Native implementations and reference adapters
> exist. Release and integration are gated by `docs/ISSUE-23-ACCEPTANCE.md`;
> implementation is not a declaration of reference conformance. The ALDEx2
> gate now checks all statistics and shared Monte-Carlo instances. ANCOM-BC's
> precise model and limitations are described in `docs/ANCOMBC-SPEC.md`.

> **ANCOM-BC is experimental in v0.1.0.** The predeclared calibration pilot found
> severe false-discovery inflation for original ANCOM-BC with four versus
> sixteen samples under a complete null: 19 of 29 successful fits made at least
> one discovery at q <= 0.05; three additional fits refused to return a result.
> This release makes no FDR-calibration claim for ANCOM-BC. See
> [`docs/LAUNCH-READINESS.adoc`](docs/LAUNCH-READINESS.adoc), the reproducible
> protocol and scripts in `benchmark/`, and [`EXPLAINME.adoc`](EXPLAINME.adoc).
> Passing numerical reference comparisons does not establish FDR control.
>
> `ancombc(...; small_sample = true)` is an opt-in correction that departs from
> the reference method. It reduces false calls in small groups and detects fewer
> true changes. See `docs/ANCOMBC-SPEC.md`.

The implementation, tests, proofs and integration work were developed
with OpenAI Codex assistance. General registration requires a human maintainer
to review and understand these contributions; automated checks and code review
do not replace that review. Verification scope is recorded in
`proofs/PROOF-STATUS.md` and `docs/ISSUE-23-ACCEPTANCE.md`.

## Input contract

Raw integer counts, as a samples × features matrix. Normalised or transformed
input is refused by type. Zeros are never handled silently: every log-ratio path
takes an explicit `ZeroPolicy` (`RefuseZeros`, `Pseudocount`,
`MultiplicativeReplacement`).

```julia
using CompositionalDA
counts = [10 0 5; 3 7 2]
z = clr(MultiplicativeReplacement(), counts)   # rows sum to 0
q = bh_adjust([0.01, 0.04, 0.2])                # equals R's p.adjust(, "BH")
```

## Proved and tested are kept apart

`proofs/agda` holds machine-checked proofs (Debian 13's Agda 2.6.4.3 with agda-stdlib 2.1, `--safe --without-K`,
no postulates) of the algebraic properties the methods rely on. Each CLR theorem is
mirrored by a Julia property test. Each property test is in turn shown to reject
a planted mutant (`test/mutants.jl`). The Benjamini–Hochberg step-up (P5: q ≥ p,
q ≤ 1, order-preserving, at the original indices) is proved over exact
rationals, assuming the input was sorted correctly; the sort itself is not
verified, and nothing about floating point is proved. Statistical properties such as calibration,
consistency and FDR control are **not** proved. R reference comparisons are
numerical checks, not proofs of those properties. PosteriorP and BiasModel
add finite aggregation and bias identities. The full table is in
[`proofs/PROOF-STATUS.md`](proofs/PROOF-STATUS.md).

## The R bridge is temporary by design

The optional reference backend calls
Bioconductor ALDEx2/ANCOMBC through RCall, shipped as a Julia package extension.
It exists for two purposes: to serve as
the test oracle, and to help researchers move off R. It has a written sunset
criterion; see [`docs/R-SUNSET.md`](docs/R-SUNSET.md).

## Running the checks

From a package checkout, instantiate its environment and run both native
estimators on reproducible synthetic raw counts:

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. examples/native_da.jl
```

The example calls `aldex2(...; mc_samples=512, seed=1)` and
`ancombc(...; prevalence=0.0, structural_zeros=true)`. ALDEx2 reports log2 CLR
differences and expected within-instance BH values; original ANCOM-BC reports
natural-log effects and structural-zero decisions. The ANCOM-BC example prints
the adverse-calibration warning above. These synthetic data demonstrate the
API, not biological validity or calibrated FDR control.

CI measures native source coverage on Julia 1.12.5, preserves `lcov.info` as an
artifact and publishes it to Codecov using the job's OIDC identity. The coverage
job is part of the blocking `CI/gate`; coverage does not establish scientific
acceptance or floating-point refinement.

```sh
julia --project -e 'using Pkg; Pkg.test()'
proofs/check.sh                                   # Debian 13: apt install agda agda-stdlib
```

## Licence

Code: MPL-2.0. Documentation: CC-BY-SA-4.0. Per-file SPDX headers are
authoritative.

## Applications in practice

The concrete target is MetaManifold's Differential Abundance tab
([JoshuaJewell/MetaManifold-WebUI](https://github.com/JoshuaJewell/MetaManifold-WebUI),
proposed as [issue #23](https://github.com/JoshuaJewell/MetaManifold-WebUI/issues/23)),
which today fits each taxon with a negative-binomial GLM or a Welch t-test on
CLR values through R. The real-world value of doing the compositional methods
natively is not speed: it is that `proofs/PROOF-STATUS.md` lets a review answer
*"is this safe and sound, or can it produce funny results?"* claim by claim --
each CLR property is either proved under `--safe` or marked tested, so a
pipeline maintainer adopts exactly as much certainty as the method carries,
instead of borrowing all of it from a paper. CI includes separate
Bioconductor comparisons for ALDEx2 and the original two-group ANCOM-BC.
The tests' existence is not evidence that they pass: the release receipt
must identify the source revision, reference versions and actual outcomes.
See `docs/ISSUE-23-ACCEPTANCE.md` for the independent release gates.
