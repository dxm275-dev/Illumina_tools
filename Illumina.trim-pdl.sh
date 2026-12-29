#!/bin/bash

usage="\n
   ===========
   This script will copy and rename PDL Illumina reads to format 'name_rundate_index_L001_R[12]_001.fastq.gz'.   
   ===========
   
   Usage: ./Illumina.sync-pdl.sh --indir --outdir --rundate --genus 

   Parameters
   --indir|-i		Path to the directory containing the raw reads pairs with expected filenames 'name_index_L001_R[12]_001.fastq.gz'.
   			Likly a sub-directory within '/path/to/FASTQ/DATA/'
   			The raw reads must be in FastQ format, and can be compressed as *fastq.gz.
   
   --outdir|-o		Path to the output directory.
   --rundate|-d		Define rundate for filename in format YYYYMMDD.
   --genus|-g		Indicate if Bordetella or Corynebacteria ('Bord' or 'Coryne' only)
   
   Options
   --force|-f  		Force overwrite existing files in the output directory

   ===========
   Dependenecies: 	parallel (on biolinux first run - 'ml parallel/20131122')
                        Execution on Rosalind must be done within an interactive job ('qlogin').
   ===========\n"

#parameter initialization and capture, from http://mywiki.wooledge.org/BashFAQ/035
indir=0;
ourdir=0;
rundate=0;
genus=0;
force=0;
while :; do
    case $1 in
        -h|-\?|--help)
            echo -e "$usage";    # Display usage
            exit
            ;;
        -i|--indir)       # Takes an option argument; ensure it has been specified.
            if [ "$2" ]; then
                indir=$2
                shift
            else
                echo 'ERROR: "--indir" required.'
                echo -e "$usage";
                exit;
            fi
            ;;
        -o|--outdir)       # Takes an option argument; ensure it has been specified.
            if [ "$2" ]; then
                outdir=$2
                shift
            else
                echo 'ERROR: "--outdir" required.'
                echo -e "$usage";
                exit;
            fi
            ;;
        -d|--rundate)       # Takes an option argument; ensure it has been specified.
            if [ "$2" ]; then
                rundate=$2
                shift
            else
                echo 'ERROR: "--rundate" required.'
                echo -e "$usage";
                exit;
            fi

	    if [[ $rundate =~ ^[0-9]{8}$ ]]; then
		runit=1;
	    else
		echo -e '\nERROR: "--rundate" must have format YYYYMMDD';
		echo -e "$usage";
		exit;
	    fi
            ;;
        -f|--force)       # Takes an option argument; ensure it has been specified.
            force=1;
            ;;
        -g|--genus)       # Takes an option argument; ensure it has been specified.
            if [ "$2" ]; then
                genus=$2
                shift
            else
                echo 'ERROR: "--genus" required.'
                echo -e "$usage";
                exit;
            fi
            ;;
        --)              # End of all options.
            shift
            break
            ;;
        -?*)
            printf 'ERROR: Unknown option: %s\n' "$1" >&2
            echo -e "$usage";
            exit;
            ;;
        *)               # Default case: No more options, so break out of the loop.
            break
    esac
    shift
done

if [[ "$indir" == 0 || "$outdir" == 0 || "$rundate" == 0 || "$genus" == 0 ]]; then
	echo -e "\nERROR: Missing paramter(s).";
	echo -e "$usage";
	exit;
fi

#check hostname
host=$(hostname);
if [[ "$host" != *"rosalind-"* ]]; then
        echo "ERROR: cannot run on Rosalind login node ($host), first start an interactive job ('qlogin').";
        echo -e "$usage";
fi

#check for dependency
echo "Checking for dependencies:"
if command -v parallel >/dev/null 2>&1 ; then
    echo -e "\tparallel:\t$(which parallel)"
    #parallel --citation > /dev/null 2>&1;
else
    echo "ERROR: parallel not found";
    exit 1;
fi

#check indir and  outdir
if [[ ! -d "$indir" ]]; then
	echo -e "\nERROR: input directory not found ($indir)";
        echo -e "$usage";
	exit 1;
fi

if [[ ! -d "$outdir" ]]; then
    echo -e "\nERROR: output directory not found ($outdir)";
    echo -e "$usage";
    exit 1;
fi

#set rsync function
function syncing {
	if [[ ! -f "$1" ]]; then #file doesn't exist
		exit;
	fi

    if [[ "$1" =~ .*"RNA".* ]] || [[ "$1" =~ .*"Undetermined".* ]] ; then
        echo -e "$1\tSkipped"
        exit;
    fi

	out=$(basename "$1" | sed "s/_S/_$3\_S/");

	if [[ -f "$2/$out" ]] &&  [[ "$4" == 0 ]]; then #output already exists
		exit;
	fi

	echo $out;
	rsync "$1" $2/$out;	

}
export -f syncing

#indir=$1;
echo -e "\nInput directory is:" $indir;
echo -e "Output directory is:" $outdir;
echo -en "Force overwrite existing files: ";
if [[ "$force" == 1 ]]; then
    echo "YES"
else
    echo "NO"
fi
echo;

if [ $genus == "Bord" ]; then
	find "$indir/" -name "*fastq*" | sort | grep -Ev "/\PC|/\CD" | parallel -j 4 -k syncing {} $outdir $rundate $force;
	
elif [ $genus == "Coryne" ]; then
	find "$indir/" -name "*fastq*" | sort | grep -E "/\PC|/\CD" | parallel -j 4 -k syncing {} $outdir $rundate  $force;
	
else
	echo -e "\nERROR: '--genus' must be either 'Bord' or 'Coryne'";
    echo -e "$usage";
	exit 1;
fi

