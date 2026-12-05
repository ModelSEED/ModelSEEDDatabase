#!/bin/sh
# unite the mappings of all reactions in one file, with each line
# holding the mapping for one atom pair of one reaction, format: rxnxxxxx atom1=atom2 
mkdir -p results
echo -n "" > results/all_mapping.txt
for rxn in $(ls -1 reaction_intermediates | sort)
do
rxn_folder=reaction_intermediates/$rxn
sed 's/,/\n/g' $rxn_folder/mapping.txt | sort > $rxn_folder/mapping.sorted.txt
cat $rxn_folder/mapping.sorted.txt | sed "s/^/$rxn /"  >> results/all_mapping.txt
done
# failsafe: if this errouneous pattern occurs, just remove it
sed -i 's/to_species://g; s/from_species://g' results/all_mapping.txt

# this file may contain errors, filter them out
grep -v 'rxn..... cpd.....:.#[0-9]*=cpd.....:.#[0-9]*$' results/all_mapping.txt > results/problem_mappings.txt
cat results/problem_mappings.txt | cut -f1 -d" " | sort -u > results/problem_rxns_with_mappings.txt
grep -v -f results/problem_rxns_with_mappings.txt results/all_mapping.txt > results/all_mapping_few_problem.txt

# now there still can exist mappings between atoms of different elements, filter them
cat results/all_mapping_few_problem.txt | sed 's/[^:]*://; s/#.*://; s/#.*//' | sort -u | grep -v -f correct_atom_pairs.txt | sed 's/^\(.\)/\1.*/' > results/problem_atom_pairs.txt
grep -f results/problem_atom_pairs.txt results/all_mapping_few_problem.txt | cut -f1 -d" " | sort -u > results/problem_rxns_with_pair_issues.txt 
grep -v -f results/problem_rxns_with_pair_issues.txt results/all_mapping_few_problem.txt > results/all_mapping_no_problem.txt
cut -d' ' -f1 results/all_mapping_no_problem.txt | sort -u > results/rxns_no_problems.txt

#cat all_mapping_no_problem.txt | cut -f1 -d" " | sort -u | wc -l

# some other derivatives
sort results/all_mapping_no_problem.txt > results/all_mapping.sorted.txt
grep ':N#' results/all_mapping.sorted.txt > results/all_mapping.N.sorted.txt
sed 's/ .*//' results/all_mapping.N.sorted.txt | sort | uniq -c | sort -n > results/all_rxn_N_count.txt
sed 's/ *//; s/ .*//' results/all_rxn_N_count.txt | sort -n | uniq -c > results/all_rxn_N_count.histo

sed 's/.* //; s/=/\n/' results/all_mapping.N.sorted.txt | sort -u > results/all_atoms.N.sorted.txt
# in how many mappings / reactions occur certain species (atoms)?
sed 's/.* //; s/=/\n/' results/all_mapping.N.sorted.txt | sort | uniq -c | sort -n > results/all_atoms.N.count.txt
# histogram, how many atoms occur in how many mappins/reactions
sed 's/ *//; s/ .*//' results/all_atoms.N.count.txt | sort -n | uniq -c > results/all_atoms.N.count.histo
