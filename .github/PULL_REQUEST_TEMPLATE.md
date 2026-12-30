<!-- SPDX-License-Identifier: CC-BY-SA-4.0 -->

## What

<!-- What changed, and why. Name every file or area touched. -->

## Claim discipline

<!-- Which claims does this change make, strengthen or weaken?
     Proved / tested / not-done must stay apart. ANCOM-BC is experimental
     in v0.1.0 and makes no FDR-calibration claim; do not imply otherwise.
     Disclose any AI assistance here. Automated checks do not replace the
     human maintainer review General registration requires. -->

## Evidence

<!-- Tests run locally (exact command and result), or say plainly that no
     local run was made and CI is the receipt. For calibration or oracle
     changes: protocol, seeds fixed before measurement, pinned reference
     versions, refusal counts separate from successes. -->

## Checklist

- [ ] Scope limited to the files named above; no gate, settings, tag,
      release or registry change unless the maintainer decided it
- [ ] New refusal paths have boundary tests; new invariants have seeded
      property/fuzz tests
- [ ] `[compat]` bounds present for every dependency touched
- [ ] Per-file SPDX headers present; licence split respected
- [ ] Documentation and changelog updated where the change is user-visible
- [ ] CI checks read back on the head commit with the full denominator
      (success / failure / skipped / cancelled), inherited red named
