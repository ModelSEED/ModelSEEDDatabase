#!/bin/bash
# this script needs ReactionDecoder-4.0.0 to be properly built and installed
# https://github.com/asad/ReactionDecoder/
# You need a current version Java (25+) and maven installed to build RDT
# To get the specific jar output, adept the pom.xml of RDT with
# rdt4.0.pom.xml.diff
# then run mvn clean install
# adapt to the correct path
rdt_path=/path/to/ReactionDecoder-4.0.0/target/rdt-4.0.0-jar-with-dependencies.jar
if [ ! -f $rdt_path ]
then
echo "rdt_path is set to '${rdt_path}', which does not exist. Please adapt run_rdt.sh."
exit
fi


# furthermore, obabel needs to be installed

# Run over all prepared reactions (i.e. subfolders of reaction_intermediates)
for rxn_folder in reaction_intermediates/rxn*
do
# Alternatively: define specifically, which rxns you want to handle
#for rxn_i in $(seq -f%05.0f 1 60859)
#do
#rxn_folder=reaction_intermediates/rxn${rxn_i}#echo $rxn_folder
cd $rxn_folder
# first: run rdt
smiles=$( cat rxn.smiles )
# for debugging: the command line
echo java -jar $rdt_path -Q SMI -q "$smiles" -g -c -b -j AAM -f TEXT
#         optionsAAM.addOption("h", "help", false, "Help page for command usage");
#        optionsAAM.addOption("Q", "formatQ", true, "Query Type (RXN/SMI)");
#        optionsAAM.addOption("q", "query", true, "Query");
#        optionsAAM.addOption("j", "job", true, "Task (AAM)");
#        optionsAAM.addOption("g", "image", false, "create png of the mapping");
#        optionsAAM.addOption("m", "mappings", false, "Report all mappings");
#        optionsAAM.addOption("u", "premap", false, "use user defined mappings");
#        optionsAAM.addOption("p", "prefix", true, "Job prefix");
#        optionsAAM.addOption("f", "formatO", true, "Output format (TEXT/XML)");
#        optionsAAM.addOption("c", "complexMode", false, "Use Rings etc. bit time comsuming");
#        optionsAAM.addOption("b", "acceptNoChange", false, "Accept Transporter Reactions (no bond change)");
# RDT tends to take very long or keep running for problematic mappings: guard against with timeout
# -g seems not to work, no PNGs created
timeout 30s java -jar $rdt_path -Q SMI -q "$smiles" -g -c -b -j AAM -f TEXT
# now split RDT output into mol-files
rm MOL_*
csplit -f MOL_ ECBLAST_smiles_AAM.rxn '/$MOL/' {*}
# handle the stuff before the first $MOL
# it contains in the last line the number of from-side and to-side molecules
from_to=$(grep -m1 -B1 '$MOL' ECBLAST_smiles_AAM.rxn | head -n 1)
from_num=$(echo "$from_to" | head -c3 | sed 's/ //g')
to_num=$(echo "$from_to" | tail -c+4 | sed 's/ //g')
rm MOL_00

rm mapping_lines.txt
counter=1

for fn2 in MOL_??
do
tail -n +2 $fn2 | grep -v '^M  CHG' > ${fn2}.mdl
# MOL_nn.mdl now contains one molecule of the rdt .rxn file
awk '(NF==16) { print $4 "\t" $14; }; (NF==15) { print $4 "\t" (0+$13); }' ${fn2}.mdl > ${fn2}.rdt_index
#-xT/nochg - RDT sometimes changes protons, leave them out of InChI
#-xa we want aux info - it contains the oririgal position in the input - the base for our mapping
obabel -i mdl  ${fn2}.mdl -o inchi -xa -xT/nochg -O ${fn2}.inchi
# and we want the inchikey, to identify the species
obabel -i mdl  ${fn2}.mdl -oinchikey -O ${fn2}.inchikey

if [ -s "${fn2}.inchikey" ]
then
#now we need the name of the molecule metabolite
#echo grep $(cat ${fn2}.inchikey) species_id_inchikey.txt
species_id=$(grep $(cat ${fn2}.inchikey) species_id_inchikey.txt | cut -f1 | sed 's/_DASH_/-/g')
if [ $(echo "$species_id" | wc -c) -gt 6 ]
then
#grep $(cat ${fn2}.inchikey) ../../species_id_inchikey.txt
#cat ${fn2}.inchikey
#echo $species_id
#echo $counter $from_num
if [ $counter -le $from_num ]
then
species_id=$(grep $species_id from_species)
mapping_side="from"
mapping_end="="
else
species_id=$(grep $species_id to_species)
mapping_side="to"
mapping_end=","
fi
echo $species_id > ${fn2}.species_id

atom_counter=0
last_element=
#from each line in InChi-Atom order we want the element and the mapping-index
#inchi-order is element-wise, so first all C, then all N, etc.
#so we use a format: <species>:<element>#<index in InChI for this atom per element - i.e. starts with 1 for every element>
if grep -q 'AuxInfo.*/N:' ${fn2}.inchi
then
	inchi_index=$(grep 'AuxInfo' ${fn2}.inchi | sed 's/^.*\/N://; s/\/.*$//; s/,/ /g')
else
	inchi_index=1
fi

#echo $inchi_index
for rdt_line in $inchi_index
do 
element_and_index=$(tail -n +$rdt_line ${fn2}.rdt_index | head -n 1)
element=$(echo "$element_and_index" | cut -f1)
mapping_index=$(echo "$element_and_index" | cut -f2)
#echo $element
#echo $mapping_index

if [ "$last_element" = "$element" ]
then
atom_counter=$(($atom_counter + 1))
else
last_element=$element
atom_counter=1
fi
echo ${mapping_index}"	${mapping_side}	"${species_id}":"${element}"#"${atom_counter}${mapping_end} >> mapping_lines.txt
done

fi #if [ -n $species_id ]
fi #if [ -s ${fn2}.inchikey ]
counter=$(($counter + 1))
done

#now create the actual mapping, remove Hydrogen atoms (which likely will not be matched)
sort -n  mapping_lines.txt | grep -v ':H#' | cut -f3 | tr '\n' ' ' | sed 's/ //g; s/,$//' > mapping.txt
cd -
done
