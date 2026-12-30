<!-- SPDX-License-Identifier: CC-BY-SA-4.0 -->
<!-- SPDX-FileCopyrightText: 2026 Jonathan D.A. Jewell (hyperpolymath) -->

# Contributing to CompositionalDA.jl

CompositionalDA is a native-Julia, two-group compositional differential
abundance package (ALDEx2 and the original ANCOM-BC model) with explicit
numerical and proof boundaries. Its professional standard is claim
discipline: every claim is labelled by the evidence that owns it, and
adverse evidence is published, not buried. Contributions are held to the
same standard.

## Before you start

- Read `README.md` (status, input contract, ANCOM-BC experimental warning),
  `EXPLAINME.adoc` (claim, owning evidence, what remains outside it) and
  `docs/LAUNCH-READINESS.adoc` (current gates and dispositions).
- ANCOM-BC in v0.1.0 is experimental and makes no FDR-calibration claim.
  Do not add wording, tests or defaults that imply otherwise. Calibration
  changes need a prespecified protocol (see
  `docs/CALIBRATION-PILOT-PROTOCOL.adoc`), fixed seeds declared before
  measurement, and refusal counts reported separately from successes.
- Proved, tested and not-done are kept apart (`proofs/PROOF-STATUS.md`).
  A numerical reference comparison is not a proof, and a proof of an
  algebraic identity is not evidence of statistical calibration.

## Development setup

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. -e 'using Pkg; Pkg.test()'
julia --project=. examples/native_da.jl
proofs/check.sh   # Debian 13: apt install agda agda-stdlib
```

Benchmarks use their own environment, which resolves the local package
through the `[sources]` path entry in `benchmark/Project.toml`:

```sh
julia --project=benchmark -e 'using Pkg; Pkg.instantiate()'
bash scripts/run-bench.sh bench-current.json
bash scripts/check-bench.sh bench-current.json benches/baseline.json
```

R and Bioconductor are needed only for the optional reference backend and
the oracle tests under `test/oracle/`; the native package needs neither
Python nor TensorFlow.

## Changes

- Keep the input contract: raw integer counts only, normalised input
  refused by type, zeros handled only through an explicit `ZeroPolicy`,
  nonconvergence is an error rather than a silent fallback.
- New refusal paths need boundary tests; new invariants need property or
  fuzz tests with fixed seeds; oracle comparisons must stay pinned to the
  declared R/Bioconductor/reference versions.
- Every dependency, weakdep, extra and `julia` itself needs a `[compat]`
  bound, and the compat lower bound is exercised in CI.
- Code is MPL-2.0 and documentation is CC-BY-SA-4.0; per-file SPDX headers
  are authoritative and new files must carry one.
- Update `CHANGELOG.md` under `[Unreleased]` when it exists on `main`;
  do not invent a version bump, tag or release. Registration, tagging and
  releases are maintainer decisions.
- Disclose AI assistance in the pull request. Automated checks and AI
  review do not replace the human maintainer review that General
  registration requires, and no contribution may assert that such a review
  has happened unless the maintainer has recorded it with a date and the
  exact commit reviewed.

## Pull requests

Use the pull request template. Tick a box only for work actually done and
verified; leave it unticked and say why otherwise. State the full check
denominator on the head commit, including skipped and cancelled checks:
inherited red is still red and must be named as such, never presented as
green.

## Security

Report vulnerabilities through `SECURITY.md` / GitHub private
vulnerability reporting, not in a public issue.
