#!/usr/bin/perl -w
use strict;
use Getopt::Long;
use File::Basename;
use Cwd 'abs_path';

my$now = qx( date +%Y%m%d );
chomp$now;
my$logs = "./";
my$ver = "4.3.8";

&GetOptions(
		'snps=s' => \my$snps, #
		'outdir=s' => \my$outdir,
 		'ref=s' => \my$reference,
        'keep' => \my$keep,
        'noref' => \my$noref,
        'hpc=s' => \my$hpc,
		'name=s' => \my$name, #
		'ver=s' => \$ver,
        	'logs=s' => \$logs
		);

($snps and $outdir and $reference and $name) or &HELP_MESSAGE;

#check hostname and hpc param
my$host=qx(hostname);
chomp$host;
if( lc$host =~ m/rosalind/ ){
    print "ERROR: Rosalind execution must use an interactive job (first run 'qlogin'), not the login node ($host).\n";
    &HELP_MESSAGE;
}
unless( (lc$hpc =~ m/rosalind/) || (lc$hpc =~ m/aspen/) ){
    print "ERROR: -hpc must be 'Rosalind' or 'Aspen'.\n";
    &HELP_MESSAGE;  

}

#confirm reference
unless( ($reference =~ m/fasta$/) || ($reference =~ m/gbk$/) ){
    print "ERROR: Reference genome must be in FASTA (*.fasta) or GenBank (*.gbk) format.\n";
    &HELP_MESSAGE;
}
unless( -f $reference){
    print "ERROR: Cannot find reference genome '$reference'\n";
    &HELP_MESSAGE;
}
my$refname = basename($reference, (".fasta", ".gbk"));
my$ref = basename($reference);
$reference = abs_path($reference);

#confirm output directory
unless ( -d $outdir ){
    print "ERROR: Output directory does not exist: '$outdir'\n";
    &HELP_MESSAGE;
}
#set absolute paths
$logs = abs_path($logs);
$outdir = abs_path($outdir);

my$count=0;
my$skip=0;

my$maxmem='';
my$maxrun='';
if ( lc$hpc eq "rosalind" ){
    $maxmem="#\$ -l max_mem=128G";
    $maxrun="#\$ -l max_runtime=00:30:00";
}

open OUT, ">$outdir/$name\.sh";

#start printing submission script
print OUT "#!/bin/bash -l
#
# Embedded Grid Engine parameters
#
#\$ -N snippy-$name-$now
#\$ -l mem_free=128G
#\$ -q all.q
$maxmem
$maxrun
#
# Refer all file reference to work the current working directory which is
# the directory from which the script was qsubbed
#\$ -cwd
#
# Logs
#\$ -o $logs/
#\$ -e $logs/
#
# Load the module
ml snippy/$ver
export TMPDIR=\$HOME/tmp

echo \"snippy-core $name\" 1>&2

snippy-core --prefix $outdir/$name \\
--ref $reference ";

#open snps list and add to script
open IN, "$snps";
while(my$s1 = <IN>){
    chomp$s1;

    #confirm snippy results
    unless( -d "$s1" ){
        print "\tERROR: Cannot find snippy directory ".$s1.". Skipping.\n";
	$skip++;
        next;
    }
    unless( -e "$s1/snps.tab" ){ 
	print "\tERROR: Cannot find snippy output 'snps.tab' in ".$s1.". Skipping.\n";
	$skip++;
	next;
    }

    print OUT " \\\n$s1";
    $count++;
}

#add other steps
print OUT "\n\n
#calculate pairwise distances
module load snp-dists
snp-dists -m $outdir/$name.aln > $outdir/$name.pairwise.tsv\;

#calculate tree from snp alignment
module load FastTree/2.1.10-SSE-OpenMP
FastTreeMP -nt -gtr < $outdir/$name.aln > $outdir/$name.fasttree.tree\;
";
#add noref output if specified
if($noref){

    print OUT "\n\n
#repeat distance and tree calculations excluding the reference
samtools faidx $outdir/$name.aln\;
touch $outdir/$name.noref.aln\;

for keep in \$(grep \">\" $outdir/$name.aln | grep -v Reference | sed 's/>//')\; do
    samtools faidx $outdir/$name.aln \$keep >> $outdir/$name.noref.aln\;
done
        
snp-dists -m $outdir/$name.noref.aln > $outdir/$name.noref.pairwise.tsv\;
FastTreeMP -nt -gtr < $outdir/$name.noref.aln > $outdir/$name.noref.fasttree.tree\;
    ";   
}
#keep some large outputs if specified
unless($keep){
    print OUT "
#remove some large output files
rm $outdir/$name.full.aln $outdir/$name.ref.fa\;\n";
}

my$tot=$count+$skip;
print "\nDONE. Submission script '$outdir/$name.sh' successfully created for $count / $tot read sets.\n\n";


##################

sub HELP_MESSAGE { die "
.Description:
   Prepares submission script for core SNP alignment with snippy, pairwise distance calculation, and tree reconstruction with FastTree from pre-computed snippy outputs.  

.Usage: $0 -snps [list.tsv] -outdir [directory] -ref [ref.fasta] -name [basename] -hpc [cluster]

   [mandatory]
   -snps	<list.tsv>	Single-column list of individual snippy output directory paths.
   -name	<name>		Basename for output files.
   -outdir	<path>	    	Full path to output directory.
   -ref         <ref.fasta> 	Full path to reference genome in fasta or genbank format (*.fasta, *.gbk), must be same reference used for SNP calculation.
   -hpc         <string>        Specify CDC HPC, must be 'Aspen' or 'Rosalind'

   
   [optional]

   -logs        <path>      	Path to output directory for HPC log files.
   -keep                        Option to keep large output files (.full.aln, .ref.fa)
   -noref                       Also calculate distances and tree without reference sequence.
   -ver		<number>	Specify version of snippy (Default = 4.3.8)

   [dependencies]

" }

