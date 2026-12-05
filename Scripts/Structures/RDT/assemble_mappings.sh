#!/bin/bash
# Assemble per-reaction mapping.txt files into one raw all_mapping.txt.
# Faithful to unite_and_filter_mappings.sh lines 3-13 (the assembly part only;
# its filtering part is superseded by Rebuild_AtomMappings_from_raw.py).
#
# Usage: assemble_mappings.sh <reaction_intermediates_dir> <out_all_mapping.txt>
set -eu
dir=${1:?usage: assemble_mappings.sh <reaction_intermediates_dir> <out_all_mapping.txt>}
out=${2:?usage: assemble_mappings.sh <reaction_intermediates_dir> <out_all_mapping.txt>}
: > "$out"
for rxn in $(ls -1 "$dir" | sort); do
    f="$dir/$rxn/mapping.txt"
    [ -s "$f" ] || continue
    sed 's/,/\n/g' "$f" | sort | sed "s/^/$rxn /" >> "$out"
done
# failsafe from upstream: strip side markers if they ever leak into rows
sed -i 's/to_species://g; s/from_species://g' "$out"
wc -l "$out"
