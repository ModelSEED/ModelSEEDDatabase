# Changelog

All notable changes to the ModelSEED biochemistry database are documented here.

Format follows [Keep a Changelog](https://keepachangelog.com). Sections are labelled by release date and git tag rather than semver, because the database's release unit is the dataset, not an API.

## Unreleased

### Fixed
- Pending entries.

---

## 2026-12-08 — v2.2.0

### Fixed
- Protonation pipeline now includes the tautomerization step; corrected Marvin 26.1 mis-assignments at pH 7 (adenine N1, histidine-type imidazoles, heterocycle/corrin ring N) via site pKa overrides (PR #327).
- Atom mappings: the 2026-11 re-run read atom labels from a running counter instead of InChI order, yielding ~70% degenerate one-to-many mappings; re-paired by AAM number with an injectivity guard and regenerated (PR #336).

### Changed
- Thermodynamics re-derived consistently with the new protonation states: Convention A GC proton shift, eQuilibrator re-ingested, dGPredictor retrained; GC↔eQuilibrator sign agreement 89.8% → 93.8%.
- Canonical reaction direction now follows the graded recommendation; 2,414 reactions changed direction.
- 30,920 of 45,708 compound records and 43,775 of 56,006 reaction records updated; equations reprinted for 17,213 reactions; `status` changed on 1,712.
- Atom mappings regenerated; 91.6% of co-mapped reactions byte-identical to v2.1.0.
- Solr indexes updated in staging and production on 2026-12-08.

### Removed
- 3 hemoglobin placeholder compounds; 6 obsolete post-2020 reactions.

Full detail: [RELEASES/v2.2.0.md](RELEASES/v2.2.0.md).

---

## 2026-10-06 — v2.1.0

2026 update, released with the NAR manuscript.

### Added
- Structure curation subsystem: PubChem validation, per-curator override pipeline, provenance sidecars.
- Multi-source thermodynamics published side by side (group contribution, eQuilibrator 3.0, dGPredictor, experimental/openTECR), each with its own energy, uncertainty and inferred direction; disagreements are visible rather than averaged.
- Evidence grading (gold/silver/bronze) on two axes (source calibration × cross-source corroboration); canonical reversibility now derives from the graded recommendation instead of the heuristic.
- Atom–atom mappings with per-reaction confidence (`clean` / `salvaged`) and symmetry-equivalence groups.
- LLM direction ensemble, published as a transparent comparison and excluded from evidence grading.
- Solr 9 with nested child documents; separate staging and production cores.

### Changed
- Compound/reaction records regenerated with the 2026 curation pipeline; 45,708 compounds / 56,006 reactions.

---

## 2026-09-15 — v2.0.0 / v2.0.1

### Fixed
- Atom mappings: run-on chains no longer manufacture spurious mapping pairs (`043167b9`).

### Changed
- Production Solr moved from the legacy flat schema onto the nested configsets; posts of incompatible payloads now fail loudly instead of silently dropping nested children.
- Repository split and cleanup for the NAR submission.

---

## 2026-08 — atom mappings & thermodynamics conventions

### Added
- Initial atom–atom mappings from the UniversalRDT/ModelSEED pipeline (2026-08-07), refreshed 2026-08-10/11, tagged `clean`/`salvaged`, marked symmetry-aware with a nested `atom_mapping` structure.

### Changed
- Group-contribution energies rebuilt under Convention A; protonation bookkeeping realigned to that convention.
- LLM ensemble direction predictions regenerated and kept separate from graded evidence.

---

## 2022 – 2026-07 — baseline

### Changed
- Stored `reversibility` is authoritative; equation/definition arrows re-printed from it.
- Stoichiometry carries explicit decimal coefficients; equations reprinted from it.
- Reaction balances and compound protonation refreshed under ChemAxon standardization (>1,600 compounds re-charged in 2023; further refreshes 2025–2026).
- Rhea/ChEBI integration; ~1,356 reactions rebalanced; large-scale structure and alias de-duplication (2022).
- eQuilibrator energies rebuilt from current structures; dGPredictor retrained on de-duplicated openTECR.
