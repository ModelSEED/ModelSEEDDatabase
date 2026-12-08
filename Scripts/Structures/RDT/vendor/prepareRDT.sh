#!/bin/sh
#Prerequisites: We need to have the relevant files from ModelSEED: Unique_ModelSEED_Structures.txt and reaction_xx.tsv (00 to 60)
# https://github.com/ModelSEED/ModelSEEDDatabase/blob/dev/Biochemistry/Structures/Unique_ModelSEED_Structures.txt
mkdir -p download
curl 'https://raw.githubusercontent.com/ModelSEED/ModelSEEDDatabase/refs/heads/master/Biochemistry/Structures/Unique_ModelSEED_Structures.txt' -odownload/Unique_ModelSEED_Structures.txt
# and https://github.com/ModelSEED/ModelSEEDDatabase/blob/dev/Biochemistry/reaction_xx.tsv  (00 to 60)
for rn in $(seq -f%02.0f 0 60); do curl "https://raw.githubusercontent.com/ModelSEED/ModelSEEDDatabase/refs/heads/dev/Biochemistry/reaction_${rn}.tsv" -odownload/reaction_${rn}.tsv; done

#Step one: create files containing pairs of id,smiles and id,inchikey 
cat download/Unique_ModelSEED_Structures.txt | grep SMILE | cut -f1,6 > results/species_id_smiles.txt
# unfortunately, the inchikey from the database is not identical with the one calculated by obabel in all cases ...
#cat Unique_ModelSEED_Structures.txt | grep InChIKey | cut -f1,6 > results/species_id_inchikey.txt
echo -n > results/species_id_inchikey.txt;
while IFS= read -r line
do
species_id=$( echo "$line" | cut -f 1);
smiles=$( echo "$line" | cut -f 2);
echo -n -e "$species_id\t" >> results/species_id_inchikey.txt
obabel -o inchikey -:"$smiles" >> results/species_id_inchikey.txt
done < results/species_id_smiles.txt
sed -i 's/\tcpd/\tno_inchikey\ncpd/g' results/species_id_inchikey.txt

echo "InCHIKey calculation done."

#Step two create the scripts, which replace species id with smiles in reaction formulas
mkdir -p generated
# first version: one sed call per species, all piped together - may be critical on some systems because of limits on fork numbers
echo '#!/bin/sh' > generated/replace_cpd_with_smiles.0.sh; cat results/species_id_smiles.txt | sed "s/\([\]\)/\1\1/g; s/^/sed 's\!/; s/\t/ \!/; s/$/ \!g' |\\\/; " | head -c -3  >> generated/replace_cpd_with_smiles.0.sh
# transform to second version: one big sed command: too many sed arguments if too many species exist (as in ModelSEED)
cat generated/replace_cpd_with_smiles.0.sh | tr '\n' ' ' | sed "s%#\!/bin/sh%%; s/' |[\] sed '/; /g" > generated/replace_cpd_with_smiles.1.sh
# final version: one sed call per 100 species, piped together
cat generated/replace_cpd_with_smiles.1.sh | sed "s/\(s\!cpd...00\)/'\n sed '\1/g;" | sed 's/$/|\\/' | head -c-3> generated/replace_cpd_with_smiles.sh

# creating files with flattened ((2) cpd00001 becomes cpd00001 + cpd00001) reaction formulas
# and from those file files with smiles formula
for rn in $(seq -f%02.0f 0 60)
do
# iteratively resolving multiples in reaction formulas: 9->8, 8->7 If formulas with >9 molecules of the same species occur, this has to be extended
cut -f1,4 download/reaction_${rn}.tsv | sed 's/(9) \([^[]*\)\[/\1 + (8) \1[/g; s/(8) \([^[]*\)\[/\1 + (7) \1[/g; s/(7) \([^[]*\)\[/\1 + (6) \1[/g; s/(6) \([^[]*\)\[/\1 + (5) \1[/g; s/(5) \([^[]*\)\[/\1 + (4) \1[/g; s/(4) \([^[]*\)\[/\1 + (3) \1[/g; s/(3) \([^[]*\)\[/\1 + (2) \1[/g; s/(2) \([^[]*\)\[/\1 + (1) \1[/g; s/(1) \([^[]*\)\[/\1[/g; s/\[[^\[]*\]//g; s/$/ /' > generated/rxn_table_flat_${rn}.txt
cat generated/rxn_table_flat_${rn}.txt | sh generated/replace_cpd_with_smiles.sh | \
sed 's/ + /./g; s/ <=> />>/; s/ -->/>>/; s/<==>/>>/; s/ //g; s/[.][.]*/./g; s/[.]>>/>>/; s/>>[.]/>>/; s/[.]$//' | grep '>>' > generated/rxn_table_${rn}.smiles.txt
done

# statistics
grep cpd generated/rxn_table_*.smiles.txt | sed 's/cpd/\ncpd/g' | grep '^cpd' | sed 's/\(^........\).*$/\1/' | sort -u > compounds_without_structure.txt
grep  cpd generated/rxn_table_*.smiles.txt | cut -f1 | sed 's/.*://' > rxns_with_cpds_without_structure.txt

# combining the individual files into generated/rxn_table.smiles.txt and generated/rxn_table_flat.txt
tail -q -n+2 generated/rxn_table_flat_*.txt > generated/rxn_table_flat.txt
cat generated/rxn_table_*.smiles.txt > generated/rxn_table.smiles.txt

# Now we handle each reaction - i.e. each line of generated/rxn_table.smiles.txt
# to create a corresponding folder in reaction_intermediates/ which is the base for
# runRDT.sh
while IFS= read -r line
do
rxn_id=$( echo "$line" | cut -f 1)
smiles=$( echo "$line" | cut -f 2)
mkdir -p reaction_intermediates/$rxn_id
# put the smiles formula of the reaction into its own file
echo $smiles > reaction_intermediates/$rxn_id/rxn.smiles
grep "$rxn_id	" generated/rxn_table_flat.txt | cut -f2 > reaction_intermediates/$rxn_id/rxn.flat_species
# create files with species ids for substrates and products
sed 's/>.*$//' reaction_intermediates/$rxn_id/rxn.flat_species | tr '+' '\n' | sed 's/[<=> ]//g; s/--//' | sort -u > reaction_intermediates/$rxn_id/from_species
sed 's/^.*>//' reaction_intermediates/$rxn_id/rxn.flat_species | tr '+' '\n' | sed 's/[<=> ]//g; s/--//' | sort -u > reaction_intermediates/$rxn_id/to_species
# create file with species id - inchikey pairs for the species of this reaction
cat reaction_intermediates/$rxn_id/from_species  reaction_intermediates/$rxn_id/to_species | sed 's/\[.*//; s/-/_DASH_/g; s/^/^/; s/$/	/' | sort -u > reaction_intermediates/$rxn_id/species.txt
grep -f reaction_intermediates/$rxn_id/species.txt results/species_id_inchikey.txt > reaction_intermediates/$rxn_id/species_id_inchikey.txt
done < generated/rxn_table.smiles.txt

#in the end, we need to have reaction_intermediates/$rxn_id/  with rxn.smiles, from_species, to_species and species_id_inchikey.txt
