#!/bin/bash
usage="\n
.Description:\n
This is a simple script to autmate downloading Illumina FASTQ files for a list of SRA run accessions using fastq-dump.

.Usage: $0 [options] 

.Parameters
	-l	Single-column list of SRA run accessions (e.g. SRR123456, ERR987654)
	-o	Output directory.

.Options
	-h	This useful information.
	-f	Force overwrite existing files.
	-a	Run with a submission script to the Aspen HPC (not available).

.Dependencies
	sratoolkit	(on Biolinux first run 'ml sratoolkit')

"
aspen=0;
force=0;
## getops
usage() { echo -e "$0 $usage" && grep " .)\ #" $0; exit 0; }
[ $# -eq 0 ] && usage
while getopts ":hafl:o:" arg; do
  case $arg in
    l) runlist=${OPTARG} ;;
    o) outdir=${OPTARG} ;;
    a) aspen=1 ;; #option flag
    f) force=1 ;;
    \?) echo -e "\nERROR: Invalid option -$OPTARG \n" >&2; usage ;;
    :) echo -e "\nERROR: Option -$OPTARG requires an argument.\n" >&2; usage ;;
    h) usage ;;
  esac
done

if [[ "$aspen" == 1 ]]; then
	echo -e "\nERROR: Option -a not avail.\n";
	usage;
fi

## check for sra-toolkit
if command -v fastq-dump >/dev/null 2>&1 ; then
	echo -e "\tfastq-dump:\t$(which fasterq-dump)"
else
	echo -e "\nERROR: sratoolkit fastq-dump not found $usage";
	exit 0;
fi

## check for output dir
if [[ ! -d $outdir ]]; then
	echo -e "\nERROR: Output directory not found. $usage";
	exit 0;
fi
	
## download function
function downloadit {
	echo -ne $1"... ";
	outdir=$2;
	
	if [[ ! -e $2/$1\_R1_001.fastq.gz ]] || [[ "$3" == 1 ]]; then
	
		fastq-dump --defline-seq '@$ac[.$si]/$ri' --defline-qual '+' \
		--split-files --gzip -O $outdir $1;
		
		#--defline-seq '@$ac.$si.$rl.$ri' --defline-qual '+$ac.$si.$rl.$ri' $1; '@$ac[.$si]/$ri'
		mv $outdir/$1\_1.fastq.gz $outdir/$1\_R1_001.fastq.gz;
		mv $outdir/$1\_2.fastq.gz $outdir/$1\_R2_001.fastq.gz;
		echo -e "\tdone";
		
	else
		echo "skip, already downloaded";
	fi

}
export -f downloadit

## main
mapfile -t acc < $runlist

parallel -j 8 -k downloadit {} $outdir $force ::: ${acc[@]};

