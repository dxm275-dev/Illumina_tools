#!/usr/bin/perl -w
use strict;
use Getopt::Long;
use File::Basename;
use Cwd 'abs_path';

my$now = qx( date +%Y%m%d );
chomp$now;
my$mincov = 10;
my$minfrac = 0.9;
my$logs = "./";
my$ver = "4.3.8";

&GetOptions(
		'reads=s' => \my$reads, #
		'outdir=s' => \my$outdir,
 		'ref=s' => \my$reference,
		'out=s' => \my$out, #
		'mincov=s' => \$mincov,
       	'minfrac=s' => \$minfrac,
		'ver=s' => \$ver,
        'logs=s' => \$logs,
        'hpc=s' => \my$hpc,
        'match' => \my$match,
        'keep' => \my$keep,
		'subdir=s' => \my$subdir,
        'target=s' => \my$target,
        'mask=s' => \my$mask
		);

($reads and $subdir and $outdir and $reference and $hpc) or &HELP_MESSAGE;

if($mask and $target){
    print "ERROR: Cannot use '-mask' and '-target' together.\n";
    &HELP_MESSAGE;
}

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

#confirm sub and snippy output directory
unless ( -d $subdir ){
     print "ERROR: Output directory does not exist: '$subdir'\n";
     &HELP_MESSAGE;
}
unless ( -d $outdir ){
    print "ERROR: Output directory does not exist: '$outdir'\n";
    &HELP_MESSAGE;
}
#set absolute paths
$logs = abs_path($logs);
$subdir = abs_path($subdir);
$outdir = abs_path($outdir);

my$count=0;

#open reads list
open IN, "$reads";
while(my$r1 = <IN>){
    chomp$r1;
    unless($r1 =~ m/trimmed.1.fastq/){
        print "\tERROR: ".basename($r1). " -- does have expected filename format (*.trimmed.1.fastq.gz). Skipping.\n";
        next;
    }
    
    #chomp $r1;
    my$r2 = $r1;
    $r2 =~ s/trimmed.1/trimmed.2/;

    unless( (-e "$r1") && (-e "$r2")){
        print "\tERROR: ".basename($r1). " -- one or more read files cannot be found. Skipping.\n";
	print "$r1\n$r2\n";
        next;
    }

    my($readid) = basename($r1) =~ /([\w-]+)(?=.trimmed.1)/;

    my$maxmem='';
    my$maxrun='';
    if ( lc$hpc eq "rosalind" ){
        $maxmem="#\$ -l max_mem=128G";
        $maxrun="#\$ -l max_runtime=00:30:00";
    }


    open QSUB, ">$subdir/snippy_$refname-$readid.sh";
    print QSUB "#!/bin/bash -l
#
# Embedded Grid Engine parameters
#
#\$ -N snippy-$readid-$now
#\$ -l mem_free=128G
#\$ -q short.q
#\$ -pe smp 4-8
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

# Load the module
ml seqtk snippy/$ver
export TMPDIR=\$HOME/tmp

echo \"snippy vs $ref\" 1>&2
echo \"$readid\" 1>&2\n\n";

    #if need to match HiSeq L001 and L002
    if( ( $match ) && ( $r1 =~ m/L001/ ) ){
        my$r3 = $r1;
        my$r4 = $r2;
        $r3 =~ s/L001/L002/g;
        $r4 =~ s/L001/L002/g;

        if( (-e "$r3") && (-e "$r4")){
            my($comb1) = basename($r1, ".gz");
            $comb1 =~ s/L001/comb/;
            my($comb2) = basename($r2, ".gz");
            $comb2 =~ s/L001/comb/;

            print QSUB "gzip -cd $r1 > $outdir/$comb1\;\n";
	    print QSUB "gzip -cd $r3 >> $outdir/$comb1\;\n";
            print QSUB "gzip -cd $r2 > $outdir/$comb2\;\n";
	    print QSUB "gzip -cd $r4 >> $outdir/$comb2\;\n";
	    print QSUB "gzip $outdir/$comb1\;\ngzip $outdir/$comb2\;\n\n";

            $r1 = "$outdir/$comb1.gz";
            $r2 = "$outdir/$comb2.gz";
	    $readid =~ s/L001/comb/;
        }
    }
    
    print QSUB "snippy --cpus \$NSLOTS --outdir $outdir/$refname-$readid \\
--mincov $mincov --minfrac $minfrac \\
--reference $reference \\";

    if( defined($target) ){ 
        $target = abs_path($target);
        print QSUB "\n--target $target \\ ";
    }elsif( defined($mask) ){
        $mask = abs_path($mask);
        print QSUB "\n--mask $mask \\ ";
    }

    print QSUB "\n--pe1 $r1 \\\n--pe2 $r2 \;\n\n" ;
    print QSUB "samtools depth -a $outdir/$refname-$readid/snps.bam > $outdir/$refname-$readid/snps.depth.tsv\;\n\n";
    print QSUB "cov=\$(cat $outdir/$refname-$readid/snps.depth.tsv | awk '{ sum += \$3 } END { printf \"%.2f\\n\", (sum / NR) }')\;\n";
    print QSUB "rlen=\$(wc -l $outdir/$refname-$readid/snps.depth.tsv | cut -f1 -d\" \")\;\n";
    print QSUB "b20=\$(cat $outdir/$refname-$readid/snps.depth.tsv | awk '\$3>=20' | wc -l)\;\n";
    print QSUB "f20=\$(echo \"scale=4 ; \$b20 / \$rlen * 100\" | bc)\;\n\n";
    print QSUB "var=\$(grep -c -v \"CHRO\" $outdir/$refname-$readid/snps.tab )\;\n";
    print QSUB "snps=\$(grep -c \"snp\" $outdir/$refname-$readid/snps.tab)\;\n";
    print QSUB "echo -e \"readid\\treference\\tdepth\\tbreadth-20x\\tfract-20x\\ttotal-var\\tsnps\" > $outdir/$refname-$readid/$readid.summary.tsv\;\n";
    print QSUB "echo -e \"$readid\\t$refname\\t\$cov\\t\$b20\\t\$f20\\t\$var\\t\$snps\" >> $outdir/$refname-$readid/$readid.summary.tsv\;\n\n";

    unless($keep){
        print QSUB "rm $outdir/$refname-$readid/snps.bam* $outdir/$refname-$readid/snps.consensus.* $outdir/$refname-$readid/snps.depth.tsv\;\n";
    }

    close QSUB;
    $count++;

}

print "\nDONE. Submission scripts successfully created for $count read sets.\n\n";


##################

sub HELP_MESSAGE { die "
.Description:
   Prepares individual submission scripts for running snippy from a list of trimmed Illumina read files.

.Usage: $0 -reads [list.tsv] -outdir [directory] -subdir [directory] -ref [ref.fasta] -hpc [cluster]

   [mandatory]
   -reads	<list.tsv>	Single-column list of trimmed R1 read file paths (*.trimmed.1.fastq.gz).
   -subdir	<path>		Full path to directory for submission scripts.
   -outdir	<path>	    	Full path to output directory for snippy.
   -ref         <ref.fasta> 	Full path to reference genome in fasta or genbank format (*.fasta, *.gbk).
   -hpc         <string>        Specify CDC HPC, must be 'Aspen' or 'Rosalind'
   
   [optional]
   -mincov      <number>    	Set snippy '--mincov' parameter (Default = 10)
   -minfrac     <float>     	Set snippy '--minfrac' parameter (Default = 0.9)
   -logs        <path>      	Path to output directory for HPC log files.
   -target      <bed>       	Limit SNP calling to regions in a bed file (snippy '--target')
   -mask        <bed>           Mask SNP calling within regions in a bed file (snippy '--mask')
   -match                       Option to automatically check for and include matching HiSeq L002 read files.
   -keep                        Option to keep large intermediate files (.bam, .depth.tsv, consensus)
   -ver		<number>	Specify version of snippy (Default = 4.3.8)

   [dependencies]

" }

