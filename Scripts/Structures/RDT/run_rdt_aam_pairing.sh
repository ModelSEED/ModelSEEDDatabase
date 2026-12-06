#!/bin/bash
# Run RDT on one prepared reaction folder and pair atoms by RDT's AAM number.
#
# THIS SCRIPT IS THE ONLY SUPPORTED RUNNER for ModelSEED atom mappings, and it
# lives HERE in ModelSEEDDatabase on purpose: the 2026-11 degenerate mappings
# (see Biochemistry/Structures/AtomMappings/README.md, "Mislabelled 2026-11
# reruns") were produced by a scratch variant of run_rdt.sh that was run OUTSIDE
# this repository and never reviewed. The upstream run_rdt.sh is vendored
# unmodified at vendor/run_rdt.sh for reference only and is UNSUPPORTED for
# regeneration. If you need a change to the pairing, patch THIS script and
# commit it here -- do not fork it into a scratch directory.
#
# Usage:
#   run_rdt_aam_pairing.sh <reaction_intermediates/rxnNNNNN> [--relabel-only]
#
# Inputs in the folder (written by prepare_local.sh):
#   rxn.smiles, from_species, to_species, species_id_inchikey.txt
# Output in the folder:
#   mapping.txt   comma-separated "cpdA:E#N=cpdB:E#M" pairs, hydrogens excluded
#   aam_lines.txt per-atom "<aam>\t<from|to>\t<cpd>:<E>#<k>" (for audit)
#
# --relabel-only skips the RDT call and re-derives mapping.txt from an existing
# ECBLAST_smiles_AAM.rxn. RDT's own mapping is correct; only the labelling step
# was ever broken, so the 2026-11 outputs can be repaired without rerunning RDT.
#
# Environment:
#   RDT_JAR      path to rdt-4.0.0-jar-with-dependencies.jar (required unless --relabel-only)
#   JAVA         java 25+ binary (default: java)
#   OBABEL       obabel binary (default: obabel)
#   RDT_TIMEOUT  per-reaction timeout (default: 900s)
#
# Differences from UniversalRDT/ModelSEED/run_rdt.sh:
#   * Pairs are formed by AAM number (an atom on the from side is paired with the
#     to-side atom carrying the same AAM number), not by sorting and
#     concatenating, so atoms RDT leaves unmapped (AAM 0) no longer glue their
#     neighbours into run-on chains.
#   * Per-element labels follow InChI canonical order. For each entry rdt_line in
#     the AuxInfo /N: list, the element and AAM number are read from line
#     $rdt_line of the molfile atom table. They must NEVER be read from a
#     separate running counter: the 2026-11 variant (run_one_fb.sh, scratch-only)
#     did exactly that, labelled atoms in molfile order, and shipped degenerate
#     one-to-many rows in ModelSEEDDatabase b35b2b62 and every rerun after it.
#   * A compound without an AuxInfo /N: list is a single heavy atom; its one atom
#     is line 1.
#   * Any reaction whose output maps one atom to two different atoms of the same
#     partner compound is rejected here (mapping.txt is not written). Pairs that
#     touch a compound occurring more than once in the reaction are exempt in
#     both directions (2 Pi, 2 glyoxylate, ...); Rebuild_AtomMappings_from_raw.py
#     enforces the invariant again on the assembled file.
set -u

folder=${1:?usage: run_rdt_aam_pairing.sh <reaction folder> [--relabel-only]}
mode=${2:-}
JAVA=${JAVA:-java}
OBABEL=${OBABEL:-obabel}
RDT_TIMEOUT=${RDT_TIMEOUT:-900s}

[ -d "$folder" ] || { echo "no such folder: $folder" >&2; exit 1; }
cd "$folder" || exit 1

# Same exclusions as prepare_local.sh (which moves these folders aside): RDT
# cannot map wildcard SMILES or compounds without structure, and a leftover
# '(' in rxn.flat_species is a coefficient the vendored flattener could not
# expand, so the SMILES reaction is unbalanced.
if grep -q '[*]' rxn.smiles || grep -q 'cpd' rxn.smiles || grep -q '(' rxn.flat_species 2>/dev/null; then
    echo "skipped (unmappable input, see prepare_local.sh): $folder" >&2
    exit 0
fi

if [ "$mode" != "--relabel-only" ]; then
    : "${RDT_JAR:?set RDT_JAR to rdt-4.0.0-jar-with-dependencies.jar}"
    rm -f ECBLAST_* MOL_* mapping.txt aam_lines.txt mol_species.txt
    timeout "$RDT_TIMEOUT" "$JAVA" -jar "$RDT_JAR" -Q SMI -q "$(cat rxn.smiles)" \
        -g -c -b -j AAM -f TEXT > rdt.log 2>&1
else
    rm -f MOL_* mapping.txt aam_lines.txt mol_species.txt
fi
[ -s ECBLAST_smiles_AAM.rxn ] || exit 0

csplit -s -f MOL_ ECBLAST_smiles_AAM.rxn '/$MOL/' '{*}' 2>/dev/null
[ -f MOL_01 ] || exit 0
from_to=$(grep -m1 -B1 '$MOL' ECBLAST_smiles_AAM.rxn | head -n 1)
from_num=$(echo "$from_to" | head -c3 | sed 's/ //g')
rm -f MOL_00

: > aam_lines.txt
: > mol_species.txt
counter=1
for fn2 in MOL_??; do
    tail -n +2 "$fn2" | grep -v '^M  CHG' > "${fn2}.mdl"
    # molfile atom line -> "<element>\t<aam>" (V2000: 16 fields, or 15 when the
    # aam column is fused with its neighbour)
    awk '(NF==16) { print $4 "\t" $14; }; (NF==15) { print $4 "\t" (0+$13); }' \
        "${fn2}.mdl" > "${fn2}.rdt_index"
    "$OBABEL" -i mdl "${fn2}.mdl" -o inchi -xa -xT/nochg -O "${fn2}.inchi" 2>/dev/null
    "$OBABEL" -i mdl "${fn2}.mdl" -oinchikey -O "${fn2}.inchikey" 2>/dev/null
    if [ -s "${fn2}.inchikey" ]; then
        species_id=$(grep "$(cat "${fn2}.inchikey")" species_id_inchikey.txt | cut -f1 | sed 's/_DASH_/-/g')
        if [ "$(echo "$species_id" | wc -c)" -gt 6 ]; then
            if [ "$counter" -le "$from_num" ]; then
                species_id=$(grep "$species_id" from_species); side="from"
            else
                species_id=$(grep "$species_id" to_species); side="to"
            fi
            echo "$species_id" >> mol_species.txt
            if grep -q 'AuxInfo.*/N:' "${fn2}.inchi"; then
                inchi_index=$(grep 'AuxInfo' "${fn2}.inchi" | sed 's/^.*\/N://; s/\/.*$//; s/[,;]/ /g')
            else
                inchi_index=1
            fi
            atom_counter=0
            last_element=
            for rdt_line in $inchi_index; do
                element_and_aam=$(sed -n "${rdt_line}p" "${fn2}.rdt_index")
                element=$(echo "$element_and_aam" | cut -f1)
                aam=$(echo "$element_and_aam" | cut -f2)
                if [ "$last_element" = "$element" ]; then
                    atom_counter=$((atom_counter + 1))
                else
                    last_element=$element
                    atom_counter=1
                fi
                [ "$aam" = "0" ] && continue
                printf '%s\t%s\t%s:%s#%s\n' "$aam" "$side" "$species_id" "$element" "$atom_counter" >> aam_lines.txt
            done
        fi
    fi
    counter=$((counter + 1))
done
[ -s aam_lines.txt ] || exit 0

# Pair by AAM number. A from-side AAM number may legitimately be shared by
# several molecule instances of the same compound (2 Pi), so keep every
# from-side atom per number rather than overwriting.
pairs=$(awk -F'\t' '
    $2 == "from" { F[$1] = (($1 in F) ? F[$1] SUBSEP : "") $3; next }
    $2 == "to" && ($1 in F) {
        n = split(F[$1], src, SUBSEP)
        for (k = 1; k <= n; k++) print src[k] "=" $3
    }' aam_lines.txt | grep -v ':H#' | sort -u)
[ -n "$pairs" ] || exit 0

# Injectivity check: one atom may not map to two different atoms of the same
# partner compound. Pairs touching a compound that occurs more than once in the
# reaction are exempt in BOTH directions: its copies share one label set in this
# format, so a single label legitimately has a partner in each copy. In
# H2O + PPi -> 2 Pi, two PPi oxygens both map to Pi:O#3 (one per Pi copy), which
# looks non-injective from the Pi side although PPi itself is unique. (The
# 2026-12-05 version exempted only the partner side and silently dropped ~1,650
# such reactions, rxn00001 included.) Multiplicity is read from the MOL blocks
# RDT wrote -- from_species/to_species list each compound once regardless of
# stoichiometry. Rebuild_AtomMappings_from_raw.py re-checks the assembled file
# with stoichiometric multiplicity from reaction_*.json.
multi=$(sort mol_species.txt | uniq -d | tr '\n' ' ')
degenerate=$(echo "$pairs" | awk -F'=' -v multi="$multi" '
    BEGIN { n = split(multi, m, " "); for (k = 1; k <= n; k++) M[m[k]] = 1 }
    {
        a = $1; b = $2
        split(a, A, ":"); split(b, B, ":")
        if ((A[1] in M) || (B[1] in M)) next
        key = a SUBSEP B[1]; if ((key in L) && L[key] != b) bad = 1; L[key] = b
        key = b SUBSEP A[1]; if ((key in R) && R[key] != a) bad = 1; R[key] = a
    }
    END { print (bad ? "yes" : "no") }')
if [ "$degenerate" = "yes" ]; then
    echo "degenerate mapping (one atom to several atoms of one partner): $folder" >&2
    exit 0
fi

echo "$pairs" | tr '\n' ',' | sed 's/,$//' > mapping.txt
