# ModelSEED Atom Mappings

Reaction-level atom-atom mappings produced by the **UniversalRDT/ModelSEED**
pipeline (Sebastian Huhn), which wraps the [Reaction Decoder Tool
(RDT)](https://github.com/asad/ReactionDecoder) around every ModelSEED reaction.

Source repository: <https://github.com/sebahu/UniversalRDT/tree/main/ModelSEED>

The raw RDT output (`all_mapping.txt`) is filtered locally by
`Scripts/Structures/Rebuild_AtomMappings_from_raw.py` to produce
`all_mapping_no_problem.txt`; see the *Local filter* section below for the
divergence from upstream's `unite_and_filter_mappings.sh`.

## Files

| File | Rows | Reactions | Description |
|---|---:|---:|---|
| `all_mapping_no_problem.txt` | 1,208,127 | 32,378 | Clean set — filtered from `all_mapping.txt` by the local row-level filter. **This is what is ingested into `reaction_*.json`'s `atom_mapping` field.** |
| `all_mapping.txt` | 1,456,896 | 33,931 | Raw superset from RDT — kept for reproducibility and re-filtering. |
| `rxns_no_problems.txt` | 32,378 | 32,378 | Just the IDs of the clean reactions (equivalent to unique keys in `all_mapping_no_problem.txt`). |
| `rxns_confidence.tsv` | 32,379 | 32,378 | Per-reaction confidence tag (`clean` or `salvaged`) written by the local filter. `clean` = every raw RDT row was already a canonical single-pair same-element row; `salvaged` = at least one raw row was a run-on chain / dangling orphan / cross-element pair / malformed and this reaction's kept pairs are a strict subset of the raw output. Ingested into `reaction_*.json` as `atom_mapping_confidence`. |
| `rxns_with_cpds_without_structure.txt` | 18,621 | 18,621 | IDs of reactions RDT could not attempt because one or more of their compounds lacks a SMILES structure in `Unique_ModelSEED_Structures.txt`. |
| `compounds_without_structure.txt` | 12,318 | — | The compound IDs (cpdXXXXX) referenced by the reactions above but missing a structure. |
| `all_rxns_with_joker.txt` | 11,993 | 11,993 | IDs of reactions whose SMILES contains a wildcard (`*`) atom — fundamentally unmappable by RDT without picking a concrete placeholder atom. Ingested here for reference; excluded from clean set by construction. |
| `species_equivalence_groups.tsv` | 20,887 | — | Per-compound InChI equivalence groups (atoms indistinguishable under the InChI canonicalization algorithm), one row per compound with at least one group. Produced by `Scripts/Structures/Build_Atom_Equivalence_Groups.py` from the SMILES in `Unique_ModelSEED_Structures.txt` via OpenBabel (pybel). Format: `cpd_id\tequivalence_groups` where `equivalence_groups` is space-separated set notation like `(O#1;O#2) (P#1;P#2)`. Consumed by `Rebuild_AtomMappings_from_raw.py` to rewrite atom-mapping row endpoints into set notation when the atom is in an equivalence class. |

## Row format

Every row in `all_mapping*.txt` is one atom-pair:

```
rxnXXXXX cpdAAAAA:E#N=cpdBBBBB:E#M
```

- `rxnXXXXX` — reaction ID
- `cpdAAAAA:E#N` — atom `N` of element `E` in reactant `cpdAAAAA`, indexed
  per element per compound in InChI canonical order (so `C#1` is the first
  carbon, `C#2` the second, etc.)
- `cpdBBBBB:E#M` — the corresponding atom on the product side
- Hydrogen atoms are excluded from mappings
- Elements are matched (C to C, N to N, etc.); rows with element mismatches
  are filtered out of the clean set

Example, for `rxn00001` (H2O + PPi → 2 Pi):

```
rxn00001 cpd00001:O#1=cpd00009:O#2
rxn00001 cpd00012:O#1=cpd00009:O#1
rxn00001 cpd00012:P#1=cpd00009:P#1
...
```

Note: because the format uses compound identity (not per-molecule instance),
when a reaction produces multiple copies of the same compound (like 2 Pi
here), the reader must consult the reaction's stoichiometry to distribute
target atoms across molecule instances.

### Symmetry-group set notation (clean file only)

Under `species_equivalence_groups.tsv`-driven symmetry rewriting,
`all_mapping_no_problem.txt` rows may use **set notation** on either
endpoint when the atom is one of an InChI equivalence class in its
compound. Set members are `;`-joined inside parentheses:

```
rxn00001 cpd00012:(O#1;O#2;O#3;O#4;O#5;O#6)=cpd00009:(O#1;O#2;O#3;O#4)
rxn00001 cpd00012:(P#1;P#2)=cpd00009:P#1
```

Semantics: "any of these atoms" on the source side maps to "any of
these atoms" on the destination side. This preserves the honest
ambiguity for symmetric groups (CO₂'s two Os, benzene's six equivalent
Cs, PPi's six equivalent terminal Os, etc.) rather than fabricating a
specific atom-to-atom pairing that RDT can't actually distinguish.
Only endpoints in an equivalence class get set-notated; endpoints that
are unique in their compound stay as single-atom refs.

The raw `all_mapping.txt` never uses set notation — it's RDT's
verbatim output. The rewriting happens in
`Rebuild_AtomMappings_from_raw.py` when the equivalence-groups table
is present.

## Integration into reaction_*.json

Each reaction present in `all_mapping_no_problem.txt` gets a single
top-level `atom_mapping` dict:

```json
"atom_mapping": {
    "confidence": "clean",
    "data": [
        "cpd00001:O#1=cpd00009:(O#1;O#2;O#3;O#4)",
        "cpd00012:(O#1;O#2;O#3;O#4;O#5;O#6)=cpd00009:(O#1;O#2;O#3;O#4)",
        "cpd00012:(P#1;P#2)=cpd00009:P#1",
        "cpd00012:O#7=cpd00009:(O#1;O#2;O#3;O#4)"
    ],
    "has_symmetry_groups": true
}
```

Field meanings:

- **`data`** — list of atom-pair strings (`cpdA:E#N=cpdB:E#M`).
  Endpoints are either a single canonical atom reference
  (`cpd00009:P#1`) or a parenthesised set (`cpd00009:(O#1;O#2;O#3;O#4)`)
  when the endpoint atom belongs to an InChI equivalence class in its
  compound. Set-notation means "any of these atoms" — chemically
  indistinguishable, no way to pick a specific one.
- **`confidence`** — `clean` or `salvaged`:
  - `clean` — every raw RDT row for this reaction was already a
    canonical single-pair same-element row. Nothing was salvaged;
    nothing had to be dropped.
  - `salvaged` — at least one raw row was a run-on chain, dangling
    orphan, cross-element pair, or malformed. The kept pairs are a
    strict subset of the raw RDT output. Sebastian's caution
    applies: *"as soon as there is one problem, there are likely more
    (hidden) problems"* — so a `salvaged` mapping may carry
    correct-looking rows that are subtly wrong elsewhere. Reachability
    / neighborhood-level use cases are largely fine; mechanism-level
    tracing (¹³C flux, exact atom fate) should filter to `clean` only.
- **`has_symmetry_groups`** — `true` when any row in `data` uses
  set notation for an endpoint. Consumers use this to switch on a
  symmetry-aware renderer / query path (see the Solr README's query
  section and the visualization discussion in the paper's methods
  §atom_mapping). `false` when every endpoint is a single canonical
  atom reference — the reaction has no InChI-detectable symmetry in
  any participating compound, or the equivalence-groups table was not
  loaded at build time (the two are indistinguishable from the field
  alone; the AtomMappings/species_equivalence_groups.tsv presence is
  the ground-truth signal).

`confidence` and `has_symmetry_groups` are **orthogonal** — a
reaction can be both `clean` and use symmetry groups; both `salvaged`
and use symmetry groups; and so on. They describe different aspects of
the mapping's provenance and precision.

Reactions not in the clean set do not carry the `atom_mapping` dict at
all. The population script lives at
`Scripts/Structures/Populate_Atom_Mappings.py`.

## Coverage

| Set | Count | % of 56,012 total ModelSEED reactions |
|---|---:|---:|
| Clean mapping present in JSON | 32,378 | 58% |
| Raw rows unrecoverable even at row level | 1,553 | 3% |
| Unmapable — compound(s) lack SMILES | 18,621 | 33% |
| Wildcard SMILES (`*` atom) — permanent | 1,725 | 3% |
| Not attempted by pipeline | 1,735 | 3% |

### Priority scope (v7.0 ModelSEEDTemplates ∪ PlantSEED_v3 Roles)

Of the 9,000 reactions used by the v7.0 templates and PlantSEED_v3 role
assignments (the union), 7,218 (80.2%) currently carry a clean atom mapping.
(Was 7,291 before the 2026-09-14 chain-salvage withdrawal, which removed 73
priority reactions whose mapping was entirely chain-derived.)
Breakdown of the 1,747 gap:

| Bucket | Count | Notes |
|---|---:|---|
| Compound(s) lack SMILES | 1,611 | blocked on structure curation |
| RDT ran but no salvageable rows | 57 | all rows malformed or element-mismatched — filter cannot rescue |
| Wildcard SMILES (`*` atom) | 42 | permanent unless placeholder atoms substituted |
| Not attempted by pipeline | 37 | RDT timed out even with extended per-reaction budget |

For the Athaliana_TAIR10 reconstruction in plantseed-v3 specifically (782
unique base reaction IDs across 1,218 modelreactions): 728 mapped (93.1%),
46 blocked on SMILES, 3 RDT-flagged, 1 wildcard, 4 pipeline-timeout.
**Not re-measured since the 2026-09-14 chain-salvage withdrawal — treat as an
upper bound until recomputed.**

### PlantSEED biomass reachability (carbon-atom trace from CO₂)

Undirected carbon-atom graph over PlantSEED reactions, seeded at
`cpd00011` (CO₂) + `cpd00242` (bicarbonate): **74 of 76** carbon-containing
biomass components reachable. **Measured before the 2026-09-14 chain-salvage
withdrawal; some of the reachability may have depended on fabricated pairs, so
this needs recomputing.** The two remaining (Glucotropaeolin, Sinalbin)
are a PlantSEED curation gap — no producing reaction exists for the benzenic
glucosinolate branch — not an atom-mapping gap.

## Local filter

`Scripts/Structures/Rebuild_AtomMappings_from_raw.py` reads
`all_mapping.txt` and rewrites `all_mapping_no_problem.txt` under a
row-level filter that recovers pairs the upstream shell filter
throws away wholesale. Upstream's `unite_and_filter_mappings.sh` rejects
the *entire reaction* if any single row is malformed; the local filter
drops only the bad rows and keeps the reaction's valid pairs.

Recoveries the local filter makes over the shell filter:

- **Two-letter elements** (`Cl`, `Fe`, `Mg`, `Zn`, `Hg`, `Br`, `Se`, …) —
  the shell filter's element slot is a single char; the local filter
  accepts 1–2 chars.
- **Dangling orphans** (`cpd00011:C#1` with no partner) — dropped at the
  row level rather than killing the reaction. The dangling row's
  intended partner is not inferred.

Element-pair whitelist is enforced by construction (only same-element
pairs are emitted); no separate whitelist file is needed.

The local rewrite raises clean coverage from 24,267 to 32,378 reactions.

### Run-on chains are dropped, not split (changed 2026-09-14)

This filter used to also split run-on chains (`A=B=C=D`) into adjacent
same-element pairs, which took coverage to 32,877 reactions. **That was
wrong.** `run_rdt.sh` assembles pairs by *position*, not identity: it
sorts the per-atom lines by RDT's atom-atom-mapping number and
concatenates their text, discarding the numbers. Every `from` line ends
`=` and every `to` line ends `,`, so whenever RDT leaves an atom
unmapped its line has no partner and the concatenation glues unrelated
atoms together. **A chain is the footprint of atoms RDT declined to map,
not a compressed set of true pairs.**

Splitting them manufactured **20,292 atom pairs across 4,150 reactions**
(1.7% of shipped rows), of which 16,512 were substrate=substrate or
product=product rows that RDT cannot emit even in principle. Upstream's
`unite_and_filter_mappings.sh` rejects all 4,523 chain-carrying
reactions outright; this filter had been keeping 4,484 of them.

Worked example, `rxn00010` (2 glyoxylate → CO₂ + tartronate
semialdehyde). RDT left the second glyoxylate's carboxyl and all of CO₂
unmapped. Positional assembly produced

```
...,cpd00040:C#2=cpd00040:O#2=cpd00040:O#3=cpd00011:O#1,cpd00011:C#1,cpd00011:O#2
```

from which the old filter extracted a self-referential
`cpd00040:(O#2;O#3)=cpd00040:(O#2;O#3)` row and an oxygen "reaching"
CO₂ — neither asserted by RDT. Both are now gone.

Recovering the *genuine* pairs inside a chain needs RDT's AAM numbers,
which `all_mapping.txt` no longer carries. That requires a fixed
`run_rdt.sh` and an RDT rerun, not a smarter filter here.

### Mislabelled 2026-11 reruns and the injectivity check (2026-12-04)

The reruns shipped in `b35b2b62`, `b6fb5f24`, `f01e904d` and `5b64c572`
paired atoms by AAM number (correct in intent), but their runner read each
atom's element and AAM number from a running counter instead of from the
InChI-ordered molfile line. Atoms were therefore labelled in molfile order,
with the per-element counter restarting at every element change. RDT's own
mappings were correct; the labels were not.

Every row was individually well-formed, so the row-level filter accepted
them and the `clean` tag rose. Example, `rxn00191` (2-oxoglutarate +
alanine ⇌ pyruvate + glutamate): 2-oxoglutarate C#1 is mapped to all three
pyruvate carbons.

Scale, defined as **reactions failing the injectivity check below** (all
elements, equivalence sets compared as units, pairs touching a multi-copy
compound exempt), measured on raw `all_mapping.txt` (2026-12-06):

| raw file | reactions failing | fraction |
|---|---:|---:|
| v2.1.0 | 4 / 32,378 | 0.01% |
| 2026-12 regeneration (relabel + RDT rerun) | 4 / 32,827 | 0.01% |
| 2026-11 reruns (`origin/dev` at `a9189ce6`) | 21,616 / 30,946 | 69.85% |

The 4 residual reactions (rxn08479, rxn28597, rxn28598, rxn60760) are
single-compound membrane transports whose two compartmental copies share
labels; they are the same in both good files.

Other counts circulating for the same defect measure different things: 59%
counts carbon only, ignores set-notation rows and reads the filtered
`all_mapping_no_problem.txt`; 75% counts all elements without any allowance;
71.44% (and 1.84% for v2.1.0, 4.69% for the 2026-12 regeneration) used an
earlier allowance that exempted only the partner's multiplicity and so also
flagged correct multi-copy reactions such as urea-1-carboxylate -> 2 CO2.
Quote the table above.

Fixes:

- `run_rdt_aam_pairing.sh` (2026-12-05): the per-reaction degeneracy exemption now
  covers a compound occurring more than once in the reaction in BOTH directions;
  the first version exempted only the partner side and silently dropped ~1,650
  reactions, rxn00001 (H2O + PPi -> 2 Pi) included.

- `Scripts/Structures/RDT/run_rdt_aam_pairing.sh` is the corrected, tracked
  runner (AAM pairing, labels read from line `$rdt_line`, per-reaction
  degeneracy rejection). `--relabel-only` re-derives `mapping.txt` from a
  saved `ECBLAST_smiles_AAM.rxn`, so the November outputs can be repaired
  without rerunning RDT.
- `Scripts/Structures/RDT/assemble_mappings.sh` assembles the per-reaction
  `mapping.txt` files into `all_mapping.txt` (the assembly part of upstream
  `unite_and_filter_mappings.sh` only — that script's filtering is superseded
  by `Rebuild_AtomMappings_from_raw.py`).
- `Rebuild_AtomMappings_from_raw.py` checks injectivity per reaction,
  treating equivalence sets as units and exempting pairs that touch a
  multi-copy compound (both directions, matching the runner; fixed
  2026-12-06 after the partner-only allowance flagged ~730 correct
  reactions), and **refuses to write output** if more than 5% of reactions
  fail (default `--max-degenerate-fraction 0.05`; v2.1.0 and the 2026-12
  regeneration sit at 0.01%, the defect at 69.85%).

Injectivity cannot detect a mislabelling that happens to be a consistent
permutation (about half of the November reactions that pass it are still
wrong). Any regeneration must also be checked against an independent decode
of RDT's output on a reaction panel, and against the previous mappings for
reactions whose structures did not change.

## Provenance and regeneration

- Tool: Reaction Decoder Tool v4.0.0 (Rahman et al.)
- Wrapper: vendored upstream files in `Scripts/Structures/RDT/vendor/`
  (source: <https://github.com/sebahu/UniversalRDT>); the supported scripts
  are `Scripts/Structures/RDT/prepare_local.sh`, `run_rdt_aam_pairing.sh` and
  `assemble_mappings.sh`. The vendored `prepareRDT.sh` (downloads from GitHub)
  and `run_rdt.sh` (positional pairing) are not run directly.
  See `Scripts/Structures/RDT/README.md` for the full procedure.
- Runtime: ~3 days on an 8-core machine for a full RDT run
- Per-reaction timeout: 900s in the supported runner
  (`Scripts/Structures/RDT/run_rdt_aam_pairing.sh`, `RDT_TIMEOUT`); the vendored
  upstream `run_rdt.sh` used 30s and is unsupported
- Regeneration path (all steps in-repo, nothing downloaded):
    1. `Scripts/Structures/RDT/prepare_local.sh <workdir>` (workdir outside
       the repository) builds `reaction_intermediates/rxn*/` from this
       working copy's `Unique_ModelSEED_Structures.txt` and `reaction_*.tsv`,
       with obabel InChIKeys cached per SMILES.
    2. Run `Scripts/Structures/RDT/run_rdt_aam_pairing.sh <folder>` per
       reaction folder (or `--relabel-only` to repair saved RDT outputs).
       Never use any other pairing loop -- see the 2026-12-04 section above.
    3. `Scripts/Structures/RDT/assemble_mappings.sh reaction_intermediates
       Biochemistry/Structures/AtomMappings/all_mapping.txt`
    4. Rerun `Scripts/Structures/Rebuild_AtomMappings_from_raw.py` to
       produce `all_mapping_no_problem.txt` + `rxns_no_problems.txt` from
       the raw file. It exits without writing if the injectivity check fails
       on more than 5% of reactions.
    5. Validate before ingesting: decode a reaction panel independently
       and diff carbon rows against the previous mappings for reactions whose
       compound structures did not change. Large unexplained churn is a red
       flag even when injectivity passes.
    6. Rerun `Scripts/Structures/Populate_Atom_Mappings.py` to update the
       `atom_mapping` field on every `reaction_*.json`.

## Future work

- Fill the ~18K unmapable-because-no-SMILES gap by feeding placeholder
  structures where possible or documenting why (abstract compounds,
  polymers, etc.).
- Regenerate the 2026-11 mappings with
  `Scripts/Structures/RDT/run_rdt_aam_pairing.sh --relabel-only` over the
  saved RDT outputs, validate as in step 5 above, and re-ingest. Until then
  the shipped `atom_mapping` fields from `b35b2b62` onward should not be used
  for atom-level tracing.
- Contribute the row-level filter back to
  `unite_and_filter_mappings.sh` upstream so downstream consumers benefit
  without needing to run the local rebuild step.
- Add a second mapper (rxnmapper — IBM RXN transformer) as a
  cross-verification source.
