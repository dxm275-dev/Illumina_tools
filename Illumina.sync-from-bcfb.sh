#!/bin/bash

#if [[ "$1" == "" ||"$2" == "" ||"$3" == "" ||"$4" == "" ||"$1" == "-help" || "$1" == "-h" ]] ; then
usage="\n
   ===========
   This script will copy and rename BCFB Illumina reads to format 'name_limsid_index_L00[12]_R[12]_001.fastq.gz'.  
   ===========
   
   Usage: ./Illumina.sync-bcfb.sh --indir --outdir --subid --genus

   Parameters
   --indir|-i		Path to the directory containing the raw reads pairs with expected filenames 'name_index_L001_R[12]_001.fastq.gz'.
   					The raw reads must be in FastQ format, and can be compressed as *fastq.gz.
   
   --outdir|-o		Path to the output directory.  
   --subid|-s		Define BCFB submission id for filename (e.g. PEN8563)   		
   --genus|-g		Indicate if Bordetella or Corynebacteria ('Bord' or 'Coryne' only)
   
   Options
   --force|-f		Force overwrite existing files in the output directory.   
   --help|-h		This helpful message.

   ===========  
   Dependenecies:	parallel  (on biolinux first run - 'ml parallel/20131122')
                        Execution on Rosalind must be done within an interactive job ('qlogin').

   ===========\n"

#parameter initialization and capture, from http://mywiki.wooledge.org/BashFAQ/035
indir=0;
ourdir=0;
subid=0;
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
        -o|--outdir)
            if [ "$2" ]; then
                outdir=$2
                shift
            else
                echo 'ERROR: "--outdir" required.'
                echo -e "$usage";
                exit;
            fi
            ;;
        -s|--subid) 
            if [ "$2" ]; then
                subid=$2
                shift
            else
                echo 'ERROR: "--subid" required.'
                echo -e "$usage";
                exit;
            fi

	    	if [[ $subid =~ ^[A-Z]{3}[0-9]{4,}$ ]]; then
				runit=1;
	    	else
				echo -e '\nERROR: "--subid" must have format similar to "ABC1234"';
				echo -e "$usage";
			exit;
	    	fi
            ;;
        -f|--force)   
            force=1;
            ;;
        -g|--genus) 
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

if [[ "$indir" == 0 || "$outdir" == 0 || "$subid" == 0 || "$genus" == 0 ]]; then
	echo -e "\nERROR: Missing paramter(s).";
	echo -e "$usage";
	exit;
fi

##check hostname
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
	if [[ ! -f "$1" ]]; then
		echo -e "$1\tNot found";
		exit;
	elif [[ "$1" =~ .*"RNA".* ]] || [[ "$1" =~ .*"Undetermined".* ]] ; then
        echo -e "$1\tSkipped";
        exit;
    fi

    #check for limsid within read filepath
	lims=$(echo $1 | grep -P -o "$3[A-Z0-9]{2,4}" | head -1);	
	#check for barcode sequence in read filename
    atgc=$(basename $1 | grep -P -o "[ATGC-]{17}");
    #check for presence of lane info; L001 or L002
    lane=$(basename $1 | grep -P -o "L00[12](?=_R)");
	
	if [[ $atgc ]]; then
		read=$(basename $1 | sed "s/$atgc/S0/" | sed "s/_$lims//");	
	else
		read=$(basename $1);	
	fi

    if [[ ! $lane ]]; then
        read=$(echo $read | sed "s/_R/_L003_R/");
    fi
	
	out=$(echo "$read" | sed "s/_S/_$lims\_S/");
	if [[ ! $lims ]]; then
		echo -e "ERROR: $(basename $1) does not match $3";
		exit;
	elif [[ -f "$2/$out" ]] &&  [[ "$4" == 0 ]]; then #output already exists
		exit;
	fi

	echo $out
	rsync "$1" $2/$out;	

}
export -f syncing


echo -e "\nInput directory is:" $indir;
echo -e "Output directory is:" $outdir;
echo -en "Force overwrite existing files: ";
if [[ "$force" == 1 ]]; then
    echo "YES"
else
    echo "NO"
fi
echo;

if [ $genus == "Bord" ];
then
	find "$indir/" -name "*fastq*" | sort | grep -Ev "/\PC|/\CD" | parallel -j 4 -k syncing {} $outdir $subid $force	
	
elif [ $genus == "Coryne" ];
then
	find "$indir/" -name "*fastq*" | sort | grep -E "/\PC|/\CD" | parallel -j 4 -k syncing {} $outdir $subid $force
	
else
	echo -e "ERROR: '--genus' must be either 'Bord' or 'Coryne'";
	echo -e "$usage";
	exit 1;
fi
