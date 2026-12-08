# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased] - TBD

### Fixed
- Pending entries.

---

## [2.2.0] - 2026-12-08

### Fixed
- Protonation pipeline now runs the tautomerization step; Marvin 26.1 mis-assignments at pH 7 (adenine N1, histidine-type imidazoles, heterocycle/corrin ring N) corrected via site pKa overrides (PR #327).
- Atom mappings: the 2026-11 re-run labeled atoms from a running counter instead of InChI order, yielding ~70% degenerate one-to-many mappings; re-paired by AAM number with an injectivity guard (PR #336).

### Changed
- Thermodynamics re-derived against the new protonation states (Convention A GC proton shift; eQuilibrator and dGPredictor re-ingested); GC–eQuilibrator sign agreement 89.8% → 93.8%.
- Canonical reaction direction now follows the graded recommendation; 2,414 reactions changed direction.
- 30,920 of 45,708 compound records and 43,775 of 56,006 reaction records updated; 17,213 equations reprinted; Sandia-corrected GC energies for 6,882 compounds.
- Solr staging and production indexes reloaded from the released data.
- Full detail in [RELEASES/v2.2.0.md](RELEASES/v2.2.0.md).

### Removed
- 3 hemoglobin placeholder compounds; 6 obsolete post-2020 reactions.

---

## [2.1.0] - 2026-10-06

### Added
- Multi-source thermodynamics published side by side (group contribution, eQuilibrator 3.0, dGPredictor, openTECR experiments), each with its energy, uncertainty and inferred direction.
- Evidence grading (gold/silver/bronze) on source calibration × cross-source corroboration; canonical reversibility now derives from the graded recommendation.
- Structure curation subsystem: PubChem validation, per-curator overrides, provenance sidecars.
- Atom–atom mappings with per-reaction confidence (`clean`/`salvaged`) and symmetry-equivalence groups.
- LLM direction ensemble, published alongside graded evidence but excluded from it.
- Solr 9 with nested child documents and separate staging/production cores.

### Changed
- Compound/reaction records regenerated with the 2026 curation pipeline.

---

## [2.0.1] - 2026-09-15

### Fixed
- Atom mappings: run-on chains no longer manufacture spurious mapping pairs.

### Changed
- Production Solr moved onto the nested configsets; incompatible payloads are now rejected instead of silently dropping nested children.

---

## [2.0.0] - 2026-09-15

### Changed
- Repository split and cleanup for the NAR Database Issue release; no data-content change intended.

---

## [1.1.2] - 2025-12-12

### Changed
- Last pre-2026 snapshot: 2023–2026 compound re-protonation and balance refresh, 2022 Rhea/ChEBI rebalancing, stored-`reversibility`-authoritative arrow printing, explicit decimal stoichiometry coefficients.

---
