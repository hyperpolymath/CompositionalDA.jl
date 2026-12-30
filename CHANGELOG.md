<!-- SPDX-License-Identifier: CC-BY-SA-4.0 -->
# Changelog

All notable changes to CompositionalDA.jl are recorded here. The format
follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and
versions follow semantic versioning once a version is tagged.

## [Unreleased]

### Added

- This changelog and `CITATION.cff`, reconstructed from the repository
  history, README and `EXPLAINME.adoc`. Documentation only: no code, API
  or version change.

### Known unresolved item

- Human-review status is recorded inconsistently and is **not** resolved
  by this changelog. `README.md` and `EXPLAINME.adoc` state that the
  completed human code review and independent scientific/numerical
  assessment remain pending, while issue #16 ("Register 0.1.0 in General")
  states "The maintainer reviewed the implementation and released it".
  One of those records needs correcting by the maintainer before any
  registration or release claim relies on either.

## [0.1.0] - submitted to General, registration held, untagged

`Project.toml` version 0.1.0. The README records v0.1.0 as submitted to the
General registry; the repository description records it as not yet
registered. No git tag exists yet; TagBot is wired so a registered version
would be tagged.

### Added

- Native-Julia two-group compositional differential abundance for raw
  integer count tables (samples × features): ALDEx2 and the original
  two-group ANCOM-BC model. Normalised or transformed input is refused by
  type, and every log-ratio path takes an explicit `ZeroPolicy`
  (`RefuseZeros`, `Pseudocount`, `MultiplicativeReplacement`).
- Optional R reference backend (Bioconductor ALDEx2/ANCOMBC through RCall)
  as a package extension, used as the test oracle, with a written sunset
  criterion in `docs/R-SUNSET.md`.
- Machine-checked Agda proofs (`--safe --without-K`, no postulates) of the
  algebraic properties the methods rely on, with `proofs/PROOF-STATUS.md`
  separating proved from tested; statistical properties such as
  calibration, consistency and FDR control are not proved.
- CI with a fail-closed `CI/gate`, Julia 1.10 and 1.12.5 legs, pinned
  R/Bioconductor oracle jobs, coverage with the native examples run, and
  estate gates (proven, estate-audit, CodeQL, cicd-squabbler advisory).

### Experimental warning

- **ANCOM-BC is experimental in v0.1.0.** The predeclared calibration pilot
  found severe false-discovery inflation for original ANCOM-BC with four
  versus sixteen samples under a complete null: 19 of 29 successful fits
  made at least one discovery at q <= 0.05, with three additional fits
  refusing to return a result. This version makes no FDR-calibration claim
  for ANCOM-BC, and passing numerical reference comparisons does not
  establish FDR control. See `docs/LAUNCH-READINESS.adoc` and
  `EXPLAINME.adoc`.
