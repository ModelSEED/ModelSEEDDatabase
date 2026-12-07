# UniversalRDT for ModelSEED
This contains the adapted application of UniversalRDT on the reactions of ModelSEED.

Main parts: prepareRDT.sh, run_rdt.sh, unite_and_filter_mappings.sh

Prerequisites: 

1) The relevant files from ModelSEED: Unique_ModelSEED_Structures.txt and reaction_xx.tsv (00 to 60).
prepareRDT.sh contains curl commands to download them from https://github.com/ModelSEED/ModelSEEDDatabase/
Comment them out, if you want provide other sources.
If names are changed, or more or fewer reaction_xx.tsv files are used, adapt prepareRDT.sh accordingly
e.g. line 23: for rn in $(seq -f%02.0f 0 60)

2) run_rdt.sh needs ReactionDecoder-4.0.0 to be properly built and installed, from: https://github.com/asad/ReactionDecoder/
You need a current version Java (25+) and maven installed to build RDT 
To get the specific jar output, adapt the pom.xml of RDT with rdt4.0.pom.xml.diff
then run mvn clean install.
Finally adapt line 9 in run_rdt.sh to point to the correct path of the built jar file
rdt_path=path/to/:ReactionDecoder-4.0.0/target/rdt-4.0.0-jar-with-dependencies.jar

Workflow:

1) run prepareRDT.sh
2) run run_rdt.sh - takes a long time, e.g. 3 days on an older 8 core processor machine
3) run unite_and_filter_mappings.sh

The scripts contain comments explaining their function, in case variation or further analysis is needed.

