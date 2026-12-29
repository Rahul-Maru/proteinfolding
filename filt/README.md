# NR SITES
### Created by Rahul Maru for the NSc Lab in the Biochemistry Dept. of the Indian Institue of Science (IISc).
### Many thanks to the Dr. Nagasuma Chandra, the lab's PI, and Sneha V., a PhD student, for their help and guidance.

## Description
This script extracts binding sites from PDB proteins and filters them to create a non-redundant set of binding sites known as NR-Sites.

It does this by clustering the binding-sites according to the 70%-sequence-similarity clusters provided on the PDB website and picking the binding site with the best resolution from each cluster.

This repo also contains several debugging scripts to verify the correctness of the output.

## How to Run
This script must be run from the `bio/filt/` directory. To run it, simply run `. nrsite.sh <step>`, where <step> is the step to start from (leave blank to start from the beginning). See the script for more details.
