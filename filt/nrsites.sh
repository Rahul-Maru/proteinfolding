#!/bin/bash

# MASTER SCRIPT TO CURATE DATABASE OF NON-REDUNDANT BINDING SITE STRUCTURES FROM THE PDB
# WRITTEN BY RAHUL MARU, AS PART OF THE NSc LAB IN THE DEPT. OF BIOCHEMISTRY, IISc
#
# SCRIPTS CAN ALSO BE RUN INDIVIDUALLY
#
# USAGE:
#	script must be run from the bio/filt/ directory
#   ./nrsites.sh            run the whole pipeline
#   ./nrsites.sh <step>     start from <step> and run everything after it (see below)
#   ./nrsites.sh -h         print this usage section and exit (also --help)
#
# OUTPUT:
#	. archive at ./out/NRsites.tar.gz
#	. unarchived folder at ./dat/struct/ligand-inclsv-binding-sites
#
# VALID STEPS:
#	. move_old					|	archives old database to ./dat/struct/old3/
#	. cluster_file_download		|	downloads file that contains PDB cluster data
#	. mkdirs					|	makes directories within ./dat/struct/
#	. pdb						|	downloads the entire PDB via rsync in .pdb/.ent format
#	. unzip_pdb					|	unzips the downloaded PDB archive
#	. extract					|	extracts binding sites from the PDB proteins
#	. sortbsites				|	sorts binding sites into subdirs based on PDB ID
#	. filter					|	filters out unwanted binding sites
#	. clusterize				|	clusters the binding sites based on cluster file
#	. reprs						|	chooses representative from each cluster
#	. move_reprs				|	moves representative binding site data to ./dat/struct/representative-binding-sites
#	. move_lig					|	adds ligand data to binding sites
#	. compress					|	compresses output directory into ./out/NRsites.tar.gz


if [[ "${BASH_SOURCE[0]}" != "${0}" ]]; then
	echo "script must be run via: ./nrsites.sh  NOT:  . nrsites.sh"
	return 1
fi

shopt -s nullglob

root=$(pwd)
n=4   # number of parallel workers

# prints the USAGE section above
usage() {
	sed -n '/^# USAGE:/,/^[^#]/{ /^[^#]/d; s/^#//; p; }' "${BASH_SOURCE[0]}"
}

timed() {
	local t0=$SECONDS
	"$@"
	local rc=$?
	local t=$(($SECONDS - $t0))

	local hrs=$(( t / 3600))
	local mns=$(( t / 60 % 60 ))
	local scs=$(( t % 60 ))

	local name=$1
	[[ $1 == "python" ]] && name=$2
	echo "$name done in ${hrs}h, ${mns}m, ${scs}s"
	echo

	return $rc
}

move_old() {
	cd "$root/dat/struct" || return 1
	local archive="old3/$(date +%Y%m%d-%H%M%S)"
	mkdir -p "$archive" || return 1
	echo "archiving existing directories to filt/dat/struct/$archive/"
	for d in */; do
		[[ "$d" == old3/ ]] && continue
		mv "$d" "$archive/"
	done
	[[ -f "$root/out/NRsites.tar.gz" ]] && mv "$root/out/NRsites.tar.gz" "$archive/"
	printf "done\n\n"
}

cluster_file_download() {
	cd "$root/dat" || return 1
	echo "downloading cluster-file"
	# -f so an HTTP error fails instead of saving the error page
	timed curl -sfO https://cdn.rcsb.org/resources/sequence/clusters/clusters-by-entity-70.txt || return 1
	printf "done\n\n"
	echo "cluster-file downloaded on $(date +%d/%m/%Y) (dd/mm/yy)" > ../DOWNLOAD_DATES.txt
}

mkdirs() {
	cd "$root/dat/struct" || return 1
	mkdir -p binding-sites filtered-binding-sites representative-binding-sites || return 1
	printf "made directories\n\n"
}

pdb() {
	cd "$root/dat/struct" || return 1
	echo "downloading pdb via rsync"
	timed "$root/src/rsyncPDB.sh" || return 1

	echo "PDB files downloaded via rsync on $(date +%d/%m/%Y)" >> ../../DOWNLOAD_DATES.txt
}

unzip_pdb() {
	cd "$root/dat/struct" || return 1
	echo "unzipping files"
	timed "$root/src/extractzip.sh"
}

extract() {
	echo "extracting molecular entity numbers into $root/dat/struct/ents2.txt"
	cd "$root" || return 1
	timed python src/extractents.py || return 1

	cd "$root/dat/struct" || return 1
	echo "extracting binding sites into $(pwd)/binding-sites"
	timed "$root/src/bsites.sh" || return 1

	echo "listing binding sites into $(pwd)/bsites.txt"
	ls -R binding-sites | grep '\.pdb$' > bsites.txt
}

sortbsites() {
	cd "$root/dat/struct" || return 1

	if [[ ! -f bsites.txt ]]; then
		echo "bsites.txt not found — run the 'extract' step first"
		return 1
	fi

	echo "pre-creating subdirectories in $(pwd)/binding-sites/"
	"$root/src/mksubdir.sh" binding-sites || return 1

	echo "sorting binding sites with $n parallel workers"
	split -n "l/$n" bsites.txt sortslice. || return 1

	# wrapper for timing purposes
	sorting_bsites() {
		local slice pid rc=0
		local pids=()
		for slice in sortslice.*; do
			"$root/src/sortbsites.sh" "$slice" &
			pids+=("$!")
		done

		# bare 'wait' always reports success, so check each worker
		for pid in "${pids[@]}"; do
			wait "$pid" || rc=1
		done
		return $rc
	}

	timed sorting_bsites
	local rc=$?
	rm -f sortslice.*
	return $rc
}

filter() {
	cd "$root/dat/struct" || return 1
	echo "creating subdirectories for filtering"
	"$root/src/mksubdir.sh" filtered-binding-sites || return 1
	printf "done\n\n"

	echo "filtering binding sites"
	cd "$root" || return 1
	timed python src/filterbsites.py || return 1

	cd "$root/dat/struct" || return 1
	ls -R filtered-binding-sites | grep '\.pdb$' > f_bsites.txt
}

clusterize() {
	cd "$root" || return 1
	timed python src/clusterize.py
}

reprs() {
	cd "$root" || return 1
	timed python src/choose_reprs.py
}

move_reprs() {
	echo "converting output .json file ($root/dat/reprs.json)
		into .txt ($root/dat/struct/cluster_reprs.txt)"
	cd "$root" || return 1
	timed python src/reprsjson_to_txt.py || return 1

	cd "$root/dat/struct" || return 1
	echo "moving representative binding sites to $(pwd)/representative-binding-sites"
	timed "$root/src/move_reprs.sh"
}

move_lig() {
	echo "copying ligands into $root/dat/struct/ligand-inclsv-binding-sites"
	cd "$root" || return 1
	timed python src/lig.py
}

compress() {
	cd "$root/dat/struct" || return 1
	echo "compressing ligand-inclsv-binding-sites/"
	timed tar czf NRsites.tar.gz ligand-inclsv-binding-sites || return 1
	mkdir -p "$root/out" || return 1
	mv NRsites.tar.gz "$root/out/" || return 1
	printf "\nNRsites COMPLETE. THE FINAL ARCHIVE CAN BE FOUND AT filt/out/NRsites.tar.gz. THE UNARCHIVED FOLDER CAN BE FOUND AT filt/dat/struct/ligand-inclsv-binding-sites. TO VERIFY OUTPUT, RUN THE SCRIPTS IN filt/src/analysis, BEARING IN MIND THAT SOME ARE OBSOLETE.\n"
}

# input validation

if [[ "$1" == "-h" || "$1" == "--help" ]]; then
	usage
	exit 0
fi

# make sure $root really is filt/
if [[ ! -f "$root/src/rsyncPDB.sh" ]]; then
	echo "src/rsyncPDB.sh not found -- script must be run from the bio/filt/ directory"
	echo "currently in: $root"
	exit 1
fi

if [[ ! -d "$root/dat/struct" ]]; then
	echo "dat/struct directory not found -- creating it"
	mkdir -p "$root/dat/struct"
fi


# driver loop -- calls all the functions

steps=(move_old cluster_file_download mkdirs pdb unzip_pdb extract sortbsites filter clusterize reprs move_reprs move_lig compress)

start="${1:-${steps[0]}}"

if [[ ! " ${steps[*]} " == *" $start "* ]]; then
	echo "unknown start step: $start"
	echo "valid steps: ${steps[*]}"
	exit 1
fi

seen=0
for step in "${steps[@]}"; do
	[[ "$step" == "$start" ]] && seen=1
	(( seen )) || continue

	if ! "$step"; then
		echo
		echo "step '$step' failed -- aborting"
		echo "fix the problem, then resume with:  ./nrsites.sh $step"
		exit 1
	fi
done
