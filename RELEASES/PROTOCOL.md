# ModelSEED Biochemistry Database — Release Protocol

Status: DRAFT for review (2026-12-02). Not yet adopted.

## 1. What gets released

The release unit is the **biochemistry database** (`Biochemistry/`), tagged in this
repository. Code-only changes (scripts, tooling, docs) do not need a release tag
unless they change how data is produced or interpreted.

## 2. Versioning

Semantic versioning on the database tag `vMAJOR.MINOR.PATCH`:

- **MAJOR** — changes the *meaning* of already-released records: protonation
  convention, charge/formula redefinition, structure re-picks that alter
  downstream interpretation.
- **MINOR** — new content or corrected-but-compatible data: new compounds or
  reactions, fixed energies/directions where the correction is a bug fix and the
  change is documented; any change that affects how released *results in the
  paper* should be interpreted must be at least MINOR and must say so.
- **PATCH** — metadata, docs, tooling; no data change (cf. v2.0.1).

Convention follows the existing tags: `v2.0.0` (2026-09-15, NAR submission state),
`v2.0.1`, `v2.1.0` (2026-10-06).

## 3. Tag content

Annotated tag on the merge commit in `dev` (e.g. `git tag -a v2.2.0 <sha>`):

- one-line identity following the existing convention:
  "ModelSEED Biochemistry Database vX.Y.Z — <what this release is>"
- **root causes** of the change (e.g. "missing tautomerization plugin in the
  protonation pipeline; Marvin 26.1 mis-protonation of select structures, fixed
  via site pKa overrides (PR #327)")
- what the release supersedes, and which PR(s) it contains
- verification summary: consistency check, validation failures (must be 0),
  allow-list charge audit, grade/direction agreement counts

## 4. Release report

Every release gets `RELEASES/vX.Y.Z.md` containing:

1. Root causes and PR references.
2. Data-diff stats vs the previous tag: compounds/reactions changed, balance-status
   transitions, canonical reversibility flips, thermodynamics shifts.
3. Verification numbers (as in the tag message).
4. **Release-bound figures**: the paper figures regenerated from this tag, embedded
   or linked, each with a one-line explanation of whether it changed and why
   (e.g. "Figure 3: GC reversible band 4,019→5,474 — the Convention A proton shift
   moved 6,882 compound GC energies onto their record protonation states").
   Figures in `Papers/*/figures/` are *release-bound*: they are regenerated only
   from a tagged checkout, never from a moving branch.

## 5. Figure regeneration rule

- Figure scripts live in `Papers/NAR_Update_2026/analysis/make_figure*.py` and read
  only shipped files via `figure_common.py` (which derives its counts from
  `Biochemistry/*.json` and the committed grade TSVs at import time).
- Procedure: `git checkout vX.Y.Z` (or a release branch cut from the tag) → run the
  figure scripts → commit the regenerated PDFs on the release branch/tag → record
  them in `RELEASES/vX.Y.Z.md`.
- Manuscript numbers quoted in `latex/` are transcribed from tagged runs only.
  The manuscript itself is **not** updated as part of a database release unless
  explicitly decided; the release report is where figure deltas are explained.

## 6. Change-impact triage

Every PR that touches `Biochemistry/*.json` must state in its description:

- does it change charge / formula / structure / thermodynamics / reversibility /
  thermo-evidence of records present in the last release tag?
- if yes → release-affecting: it needs a tag + `RELEASES/vX.Y.Z.md` + figure
  regeneration before merge into dev (or immediately after, but the tag must
  land on the same content the report describes).

## 7. Current release in flight

`v2.2.0` (minor) on dev @ `77794dc6` (PR #336 on top of PR #327): Marvin 26.1 pH-7
protonation with site pKa overrides and full downstream regeneration, plus the
atom-mapping regeneration/injectivity fix (PRs #327, #336). Root causes: (1) the
tautomerization plugin step was absent from the protonation pipeline, (2) Marvin
26.1 mis-protonates select structures (adenine N1, histidine-type imidazoles,
audited heterocycles), corrected by reweighting Marvin's microspecies distribution,
(3) the 2026-11 atom-mapping rerun read atom labels from a running counter instead
of the InChI-ordered molfile line (≈70% of mapped reactions had degenerate
one-to-many mappings), fixed by the AAM-pairing runner + injectivity guard.
Report: `RELEASES/v2.2.0.md`, including regenerated Figures 1–3 + S1 with change
explanations.
