#!/bin/bash
# Build the per-reaction RDT inputs (reaction_intermediates/rxn*/) from THIS
# working copy of ModelSEEDDatabase. Nothing is downloaded.
#
# Usage:
#   prepare_local.sh <workdir>
#
# <workdir> must be OUTSIDE this repository: the build writes download/,
# results/, generated/, ~33k reaction_intermediates/ folders and two
# statistics files into it.
#
# Source files (read from the working copy this script lives in, including any
# uncommitted or unpushed changes):
#   Biochemistry/Structures/Unique_ModelSEED_Structures.txt
#   Biochemistry/reaction_00.tsv .. reaction_60.tsv
#
# Relationship to the vendored vendor/prepareRDT.sh (never edited):
#   lines  1-7   curl from GitHub (structures from master, reactions from dev)
#                -> REPLACED: the files are copied from this working copy.
#   lines  9-23  species_id_smiles.txt, then one obabel call per compound for
#                species_id_inchikey.txt
#                -> REPLACED: same commands, same output format, but each
#                InChIKey is cached per (obabel version, SMILES), so only new
#                or changed SMILES are recomputed and duplicate SMILES are
#                computed once.
#   lines 25-71  SMILES reaction strings and the reaction_intermediates/ folders
#                -> EXECUTED VERBATIM from the vendored file.
#   afterwards   folders RDT cannot map (wildcard SMILES, compounds without
#                structure, coefficients the vendored flattener cannot expand)
#                are moved to skipped_intermediates/ and listed with a reason
#                in results/rxns_skipped.tsv.
# The vendored file is pinned by sha256 below. If it is ever re-vendored the
# script refuses to run until someone re-checks that the line ranges above
# still mean the same thing and updates PREPARE_SHA256.
#
# Why obabel and not the database's own InChIKey column: run_rdt_aam_pairing.sh
# identifies each molecule in RDT's output by an InChIKey it computes with
# obabel, and looks it up in species_id_inchikey.txt. The database keys do not
# always agree with obabel's (upstream comment, prepareRDT.sh line 11), so the
# lookup table must be built with the same obabel binary the runner uses.
#
# Environment:
#   OBABEL          obabel binary; MUST be the same one run_rdt_aam_pairing.sh
#                   uses (default: obabel)
#   INCHIKEY_CACHE  cache file, "obabel_version<TAB>SMILES<TAB>InChIKey" per
#                   line, empty key = obabel failed (default:
#                   <workdir>/inchikey_cache.tsv). Point several runs at one
#                   persistent file to reuse it across regenerations.
set -eu

PREPARE_SHA256=666e47d6564ae052a1fc8770a65921d7156af39f2f72cad4027f4e0aec18e33f

work=${1:?usage: prepare_local.sh <workdir>}
OBABEL=${OBABEL:-obabel}
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../../.." && pwd)
vendored=$here/vendor/prepareRDT.sh

echo "$PREPARE_SHA256  $vendored" | sha256sum -c --quiet - || {
    echo "vendor/prepareRDT.sh does not match the pinned sha256; re-check the line" >&2
    echo "ranges documented in this script before updating PREPARE_SHA256" >&2
    exit 1
}

mkdir -p "$work"
work=$(cd "$work" && pwd)
case "$work/" in
    "$repo"/*) echo "workdir $work is inside the repository $repo; use a directory outside it" >&2
               exit 1 ;;
esac

cd "$work"
mkdir -p download results

# --- replaces vendored lines 1-7: local copies instead of curl -----------------
cp "$repo/Biochemistry/Structures/Unique_ModelSEED_Structures.txt" download/
for rn in $(seq -f%02.0f 0 60); do
    cp "$repo/Biochemistry/reaction_${rn}.tsv" download/
done
echo "staged structures and 61 reaction tables from $repo"

# --- replaces vendored lines 9-23: same output, cached obabel ------------------
cat download/Unique_ModelSEED_Structures.txt | grep SMILE | cut -f1,6 > results/species_id_smiles.txt

ver=$("$OBABEL" -V 2>/dev/null | head -n 1)
[ -n "$ver" ] || { echo "cannot run $OBABEL -V" >&2; exit 1; }
cache=${INCHIKEY_CACHE:-$work/inchikey_cache.tsv}
touch "$cache"

export LC_ALL=C
cut -f2 results/species_id_smiles.txt | grep -v '^$' | sort -u > results/smiles.unique
awk -F'\t' -v ver="$ver" '$1 == ver { print $2 }' "$cache" | sort -u > results/smiles.cached
comm -23 results/smiles.unique results/smiles.cached > results/smiles.todo
echo "InChIKeys: $(wc -l < results/smiles.unique) unique SMILES," \
     "$(wc -l < results/smiles.todo) to compute with $ver"
while IFS= read -r smiles; do
    # same call as vendored line 19; first line only (one key per SMILES)
    key=$("$OBABEL" -o inchikey -:"$smiles" 2>/dev/null | head -n 1)
    printf '%s\t%s\t%s\n' "$ver" "$smiles" "$key" >> "$cache"
done < results/smiles.todo

# same format as vendored lines 13-21 after its sed: "cpd<TAB>key", failures
# as "cpd<TAB>no_inchikey"
awk -F'\t' -v ver="$ver" '
    NR == FNR { if ($1 == ver) K[$2] = $3; next }
    { k = ($2 in K) ? K[$2] : ""; print $1 "\t" (k == "" ? "no_inchikey" : k) }
' "$cache" results/species_id_smiles.txt > results/species_id_inchikey.txt
unset LC_ALL
echo "InCHIKey calculation done."

# --- vendored lines 25-71, verbatim --------------------------------------------
sed -n '25,$p' "$vendored" | bash

# --- set aside folders RDT cannot map ------------------------------------------
# The vendored script builds a folder for every reaction. Three classes can
# never yield a mapping and are moved to skipped_intermediates/ so the runner
# loop over reaction_intermediates/rxn* only sees runnable reactions:
#   wildcard           rxn.smiles contains '*' (abstract R-group compounds)
#   no_structure       rxn.smiles still contains a cpd id (compound without SMILES)
#   stoichiometry      rxn.flat_species still contains '(': the vendored
#                      flattener expands integer coefficients 1-9 only, so a
#                      fractional (0.5 O2) or >9 coefficient is left as a
#                      literal token and the SMILES reaction is unbalanced.
#                      Not normalised here: dropping the coefficient would hand
#                      RDT a different reaction. None of these was mapped in
#                      v2.1.0 or the 2026-11 runs either.
# Reasons are written to results/rxns_skipped.tsv (first matching reason).
mkdir -p skipped_intermediates
: > results/rxns_skipped.tsv
for d in reaction_intermediates/rxn*; do
    [ -d "$d" ] || continue
    reason=
    if grep -q '\*' "$d/rxn.smiles"; then reason=wildcard
    elif grep -q 'cpd' "$d/rxn.smiles"; then reason=no_structure
    elif grep -q '(' "$d/rxn.flat_species"; then reason=stoichiometry
    fi
    if [ -n "$reason" ]; then
        printf '%s\t%s\n' "${d##*/}" "$reason" >> results/rxns_skipped.tsv
        mv "$d" skipped_intermediates/
    fi
done
echo "skipped: $(cut -f2 results/rxns_skipped.tsv | sort | uniq -c | tr '\n' ' ')"

echo "reaction folders: $(ls -1 reaction_intermediates 2>/dev/null | wc -l) runnable in $work/reaction_intermediates," \
     "$(ls -1 skipped_intermediates | wc -l) in skipped_intermediates"
