# RDT atom-mapping pipeline (ModelSEEDDatabase-owned)

This directory is the **only supported path** for regenerating
`Biochemistry/Structures/AtomMappings/all_mapping.txt`. It exists because the
2026-11 reruns were produced by an unreviewed scratch variant of the upstream
runner and shipped degenerate one-to-many mappings in 71% of reactions (see
`Biochemistry/Structures/AtomMappings/README.md`, "Mislabelled 2026-11 reruns").

## Layout

| Path | Owned by | Editable? |
|---|---|---|
| `run_rdt_aam_pairing.sh` | **us** | yes — the supported runner (AAM-number pairing, correct InChI-ordered labelling, per-reaction degeneracy rejection, `--relabel-only`) |
| `prepare_local.sh` | **us** | yes — builds `reaction_intermediates/` from this working copy; never downloads |
| `assemble_mappings.sh` | **us** | yes — assembles per-reaction `mapping.txt` into `all_mapping.txt` |
| `vendor/` | upstream (sebahu/UniversalRDT) | **never edit**; update by re-vendoring + `VENDORED_FROM` note |

`vendor/` contains verbatim upstream `prepareRDT.sh` (**do not run directly** —
it downloads from GitHub; `prepare_local.sh` executes its lines 25–71
verbatim and replaces only the download and InChIKey steps), `run_rdt.sh`
(**unsupported** for regeneration — positional pairing), `unite_and_filter_mappings.sh`
(only its assembly lines 3–13 are used; filtering is superseded by
`Rebuild_AtomMappings_from_raw.py`), `rdt4.0.pom.xml.diff`, and `README.md`.

## Building the RDT jar

```
# in a ReactionDecoder 4.0.0 checkout:
patch pom.xml < vendor/rdt4.0.pom.xml.diff   # adds the AAM output fields
mvn clean install
# jar lands at target/rdt-4.0.0-jar-with-dependencies.jar
```

Requires Java 25+ and maven. Point `RDT_JAR` at the built jar.

## Regeneration commands

Everything is built from the working copy these scripts live in — structures
and reaction tables included, uncommitted changes included. Nothing is
downloaded. The build directory must be outside the repository
(`prepare_local.sh` refuses otherwise); it receives `download/`, `results/`,
`generated/` and ~33k `reaction_intermediates/` folders.

```
# 0. build the per-reaction inputs from THIS working copy
RDT=/path/to/ModelSEEDDatabase/Scripts/Structures/RDT
work=/scratch/.../rdt_work
export OBABEL=/path/to/obabel            # the same binary the runner will use
export INCHIKEY_CACHE=/scratch/.../inchikey_cache.tsv   # optional, persistent
bash $RDT/prepare_local.sh $work
cd $work
# unmappable reactions (wildcard SMILES, no structure, coefficients the
# vendored flattener cannot expand) are moved to skipped_intermediates/ and
# listed in results/rxns_skipped.tsv; reaction_intermediates/ holds only
# runnable folders (~33k of ~56k)

# 1. run RDT per folder with the supported runner (default timeout 900s/reaction;
#    upstream run_rdt.sh used 30s — do not mix the two)
export RDT_JAR=/path/to/rdt-4.0.0-jar-with-dependencies.jar
export JAVA=/path/to/java25
ls -d reaction_intermediates/rxn* | xargs -P 16 -I{} bash $RDT/run_rdt_aam_pairing.sh {}
# to repair the 2026-11 outputs without rerunning RDT:
#   bash $RDT/run_rdt_aam_pairing.sh <folder> --relabel-only

# 2. assemble the raw file
bash $RDT/assemble_mappings.sh reaction_intermediates /path/to/ModelSEEDDatabase/Biochemistry/Structures/AtomMappings/all_mapping.txt

# 3. filter + injectivity check (refuses to write if >10% of reactions fail)
cd /path/to/ModelSEEDDatabase/Scripts/Structures
python3 Rebuild_AtomMappings_from_raw.py

# 4. validate BEFORE ingesting: decode a reaction panel independently and diff
#    carbon rows against the previous mappings for reactions whose structures
#    did not change (see AtomMappings/README.md)

# 5. ingest into reaction_*.json
python3 Populate_Atom_Mappings.py
```

## InChIKeys and obabel

`run_rdt_aam_pairing.sh` identifies each molecule in RDT's output by an
InChIKey it computes with obabel, and looks it up in the per-reaction
`species_id_inchikey.txt`. That table therefore has to be computed with the
**same obabel binary**; the database's own `InChIKey` column does not always
agree with obabel (upstream comment in `vendor/prepareRDT.sh`, line 11), and a
mismatch silently drops the molecule from the mapping.

`prepare_local.sh` keeps a cache keyed on (obabel version, SMILES): about 37k
compounds with SMILES but only ~35k distinct SMILES, and between regenerations
only new or changed SMILES need computing. Keep `INCHIKEY_CACHE` on persistent
storage to reuse it; switching obabel versions invalidates it automatically.
