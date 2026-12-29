#!/usr/bin/perl -w
use strict;
use Getopt::Long;
use File::Basename;

my$now = qx( date +%Y%m%d%H%M );
chomp$now;

&GetOptions(
		'in=s' => \my$in, # tsv R1fastq-bioproject-biosample-[HM]iSeq
		'reads=s' => \my$readsdir, # path to directory with raw fastq files
		'reports=s' => \my$reports, # path to directory with trimming reports 
		'dir=s' => \my$subdir,
		'q' => \my$quiet,
		'out=s' => \my$out # output table
		);

($in and $readsdir and $reports and $out and $subdir) or &HELP_MESSAGE;

#check if output file exists
#check if $readsdir and $reports exist

my$count=0;
my@missing=();
#my$scicomp = "/path/to/analysis/ncbi-submission-files";
my$paths = $out . ".paths";

open OUT, ">$out";
open PATHS, ">$paths";
open IN, "$in";
while(my$i = <IN>){
	$i =~ s/"^M"//g;
	$i =~ s/\r//g;
	chomp$i;
	my($r1, $bioproject, $biosample, $instrument) = split("\t", $i);

	# check bioproject and biosample formats
	unless(( $bioproject =~ m/PRJNA[0-9]{6}/) && ($biosample =~ m/SAMN[0-9]{8}/)){
		push(@missing, $r1);
		next;
	}
	# skip any rogue Hiseq L002 or R2 reads
	if(($r1 =~ m/L002/) || ($r1 =~ m/_R2/)){
		push(@missing, $r1);
		next;
	}

	# prepare column attributes
	my($readid) = $i =~ /([\w-]+)(?=_L00)/;
	my$lib_id = join("_",($bioproject, $biosample, $readid));
	my($pdlid) = $i =~ /^([a-z,A-Z,0-9-]+)/;
	my$title = &TITLE($bioproject, $pdlid);

	my$platform = "WGS\tGENOMIC\tRANDOM\tpaired\tILLUMINA\tIllumina $instrument";
	if($instrument =~ /HiSeq/){
		$platform .= " 2500";
	}
	
	# get all matching read pair fastq files found in $readsdir
	my@readpaths = &ALLREADS( $readsdir, $readid);
	my@allreads = ();
	foreach my$r (@readpaths){ push(@allreads, basename($r))};

	# skip any with no reads in $readsdir
	unless( (scalar(@allreads) == 2) || (scalar(@allreads) == 4)  ){
		push(@missing, $r1);
		next;
	}

	my@readsout = ();
	foreach my$r2 (@allreads){ push(@readsout, "$subdir/$r2")};

	# check coverage
	&COV_CHECK( $reports, \@allreads, $i );

	# print everything out
	unless($quiet){ print join("\t",($r1, $readid, $pdlid, scalar(@allreads) )). "\n" };

	print OUT join("\t",($bioproject,$biosample,$lib_id,$title,$platform,"Shotgun","fastq",@readsout))."\n";
	print PATHS join("\n", @readpaths)."\n";

	$count++;	
}

print "\nDone. Processed $count readsets. Failed to output information for ".scalar(@missing).":\n";
print "\t". join("\n\t",@missing)."\n\n";

sub ALLREADS {
	my$reads = qx( find $_[0] -name "*$_[1]*fastq.gz" | sort );
	chomp$reads;
	my@rpaths = split("\n",$reads);
	return(@rpaths);
}

sub TITLE {
	my$title = "Whole-genome sequencing of ".$_[1];
	if($_[0] =~ /287884/){
		$title = "Whole-genome sequencing of Bordetella ".$_[1];
	}elsif($_[0] =~ /5418/){
		$title = "Whole-genome sequencing of Corynebacterium ".$_[1];
	}elsif($_[0] =~ /279196/){
		$title = "Whole-genome sequencing of Bordetella pertussis ".$_[1];
	}
	return($title);
}

sub COV_CHECK {
	my$reports = $_[0];
	my@fastq = @{$_[1]};

	foreach my$r (@fastq){
		if($r =~ m/_R1_/ ){
			my($rid) = $r =~ /([\w-]+)(?=_R1)/;
			my$rep = qx(find $reports/ -name "*$rid*" );
			chomp$rep;
			if( -e $rep ){
			#my$cov = qx( cat $reports/*$rid* | grep "Trimmed cov" | cut -f3 -d" " );
				my$cov = qx( cat $rep | grep "Trimmed cov" | cut -f3 -d" " );
				chomp$cov;
			#print $rid."\t".$cov."\n";
				if( $cov < 50){
					print "\tWARNING - LOW COVERAGE: $r\t$cov\n";
				}
			}else{
				print "\tWARNING - NO COVERAGE information: $r\n";
			}	
		}
	}
}


sub HELP_MESSAGE { die "
.Description:
   Compiles Illumina read info for SRA submission.

.Usage: $0 -in [table.tsv] -out [table.tsv] -reads [directory] -dir [directory]

   [mandatory]
   -in		<table.tsv>	Four-column tab-separated table of R1 read files to upload, must be in format:
				Reads.R1.fastq.gz, PRJNA0123, SAMN0123, [HM]iSeq

   -out		<table.tsv>	New output table of SRA metadata attributes
   -reads	<directory>	Path to directory containing raw fastq files listed in column-1.
   -reports	<directory>	Path to direcotry containing trimming reports for fastq files listed in column-1.
   -dir		<directory>	Name of subdirectory within 'analysis/ncbi-submission-files' where files will be copied.

   [optional]
   -q				Quiet, only print warning messages.

   [dependencies]

" }
