#!/usr/bin/perl

use warnings;
use strict;
use Getopt::Long;
use File::Basename;
use Cwd qw(abs_path getcwd);
use POSIX ":sys_wait_h";
use FindBin qw($Bin);
use lib "$Bin/../lib";
use ToolsCfg;

=begin Explanation parameters for softwares and genome files

software:
    fastqc  => "/thinker/net/logs/Softwares/FastQC/fastqc",
    iTools  => "/thinker/dstore/r3data/qiaozy2/iTools_Code/iTools",
    bwa     => "/thinker/dstore/r3data/qiaozy2/bwa-0.7.13/bwa",
    sortSam => "/thinker/net/logs/Softwares/picard/build/libs/picard.jar",
    buildIndex => "/thinker/net/logs/Softwares/picard/build/libs/picard.jar",
    varscan    => "/thinker/dstore/r3data/qiaozy2/VarScan.v2.3.8.jar",
    cutadapt   => "/usr/bin/cutadapt",
    samToFastq => "/thinker/net/logs/Softwares/picard/build/libs/picard.jar"

genome files:
    refFa = "/thinker/dstore/r3data/AnalysisET/Reference/Ubuntu-Congr/hg19_UCSC/genomics/genome.fa";
    bwaIndex="/thinker/dstore/r3data/AnalysisET/Reference/Ubuntu-Congr/hg19_UCSC/BWAindex/genome.fa";
    annoDB = "/thinker/dstore/r3data/qiaozy2/humandb/";

Sample label:
    sample="S001";
    group="NGS";
    platform="Ion_Torrent";

=end
=cut

# Initialize softwares and genome files
my %soft   = %ToolsCfg::BioTools;
my %dbFile = %ToolsCfg::geno_lib;
my %label  = %ToolsCfg::MetaInfo;

=doc begin  Interpretation of the script

WorkFlow
    1. FastQC
       Reads_Stat
       Mapping
       Sort_Alignment
       Variant_Calling
       Stat
    2. Cutadapt_probe
       Mapping
       Sort_Alignment
       Extract_Reads
       Comparison_Stat

Sub
    read_List
    VarScan_Shell
    Probe_Shell

=doc end
=cut

##### create Results Directory  #####


my $usage = <<USAGE_end;
Usage:
    perl $0 -i fq_list -d fastq_dir -b ontarget-bed [-o output_dir] [-n process_number] [-auto] [-t time]
    
        -i <file> the file name of list, which store fq_file names 
        -d <directory>  the directory of Fastq files
        -o <directory>  the directory of output Directory
        -b <bedfile>  the absolute path of bed file for Ontarget Calculation
        -q <Integer Number>  Average quality for VarScan    
        -n <Integer Number>  Maximal Parallel running process for sample
        -a <directory> summary of all sample analysis results
        -c <boolean>   whether to do cut adaptor for VarScan and Probe analysis, default Not
        -t <character> Date for generating machine learning data
        -autoP   <boolean>    whether to do Probe analysis automatically and skip bwa-VarScan and PFSFFusion, default Not   
        -autoV   <boolean>    whether to do VarScan analysis automatically and skip Probe and PFSFFusion, default Not   
        -autoF   <boolean>    whether to do Fusion analysis automatically and skip bwa-VarScan and Probe, default Not   
        -h/help <boolean>    Print help of current program
        
USAGE_end


##### Get current time for name of result directory #####

my ($sec,$min,$hour,$day,$mon,$year,$wday,$yday,$isdst) = localtime();
my $year_t = $year + 1900;
my $month = $mon + 1;
my $Month = (sprintf "%02d", $month);
print $year_t."-".$Month."-".$day." ".$hour.":".$min.":".$sec."\n";

my %DATA = (
   '01'        =>         'Jan',
   '02'        =>         'Feb',
   '03'        =>         'Mar',
   '04'        =>         'Apr',
   '05'        =>         'May',
   '06'        =>         'Jun',
   '07'        =>         'Jul',
   '08'        =>         'Aug',
   '09'        =>         'Sep',
   '10'        =>         'Oct',
   '11'        =>         'Nov',
   '12'        =>         'Dec',
   );

my $fqList ;
my $ODIR = "Results_".$year_t."_".$month."_".$day ;
my $DATA = $year_t."_".$DATA{$Month}."_".$day;
my $FQ_DIR ;
my $S_Dir = "$Bin/../lib";
my $Bed_Dir = "$Bin/../bed";
my $bed_file;                                      ## add bed option
my $qualAvg = 30; 
my $P_num = 3; 
my %Primer=();

my $autoVar    = 0 ;
my $autoProbe  = 0 ;
my $autoFusion = 0 ;
my $cutad      = 0 ;                                  ## cutadapt option
my $all_summ       ;                                  ## all sample analysis table results
my $help           ;

# Get parameters

GetOptions(
    'i|input=s'     => \$fqList,
    'd|fq=s'        => \$FQ_DIR,
    'o|output=s'    => \$ODIR,
    'b|ontar_bed=s' => \$bed_file,                        ## Add bed option for Uniformity
    'q|avg_qual=i'  => \$qualAvg,
    'n|num_p=i'     => \$P_num,
    'autoP!'        => \$autoProbe,
    'autoV!'        => \$autoVar,
    'autoF!'        => \$autoFusion,
    'c|cut!'        => \$cutad,
    't|time=s'      => \$DATA,
    'a|allreport=s' => \$all_summ,
    'h|help'        => \$help );
    
    
die "$usage" unless ($fqList && $FQ_DIR && $bed_file && $all_summ);

if ($help) {
    print $usage;
    exit;
}

my @data=split/\_/,$DATA;
my $Data_Time = $data[0]."_".$DATA{$data[1]}."_".$data[2];
$bed_file =~ /ontarget([\d\D]*)\.bed/;
my $U_bed="probe".$1.".bed";
system("perl $S_Dir/get_probe_information.pl -i $Bed_Dir/Probe-information.txt -l $fqList -d $S_Dir -t $Data_Time -p $U_bed -s $Bed_Dir/Sample_name.bed");
system("$soft{twoBitToFa} $dbFile{hg38_2bit} -bed=$bed_file $Bed_Dir/ontarget.fa");
system("python $S_Dir/Get_Base.py $bed_file $Bed_Dir/ontarget.fa $Bed_Dir/ontargetBase.txt");
##### create Results Directory  ##### 


if (-d $ODIR){
    print "Output Directory has been created, Please use other name.\n";
    exit;
} else {
    mkdir $ODIR;
}

mkdir("$ODIR/Fastq", 0755) or die "Can\'t create directory Fastq, $!";
system("ln -s $FQ_DIR/IonXpress* $ODIR/Fastq");

mkdir("$ODIR/Work_shell", 0755) or die "Can\'t create directory Work_shell, $!";
mkdir("$ODIR/Varscan_analysis", 0755) or die "Can\'t create directory Varscan_Analysis, $!";
mkdir("$ODIR/Probe_analysis", 0755) or die "Can\'t create directory Probe_Analysis, $!";
mkdir("$ODIR/Fusion_analysis", 0755) or die "Can\'t create directory Fusion_Analysis, $!";

##### Generate file and set work directory #####

system("cp $fqList $ODIR/Work_shell");
chdir("$ODIR/Work_shell");

my $WORK_DIR = abs_path(getcwd);

my $Out_Dir = abs_path("../");

my $V_Dir = abs_path("$Out_Dir/Varscan_analysis");
my $P_Dir = abs_path("$Out_Dir/Probe_analysis");
my $T_Dir = abs_path("$Out_Dir/Fusion_analysis");
my $FQ = abs_path("$Out_Dir/Fastq");


my %Probes = &get_probe("$Bed_Dir/Probe-information.txt");


my %Sample_Probes = &get_sample($fqList);
my @Sample_Files = keys(%Sample_Probes);

##### Main data processing  #####

&Probe_Shell(@Sample_Files);

&VarScan_Shell(@Sample_Files);

#&Fusion_shell(@Sample_Files);

    
if (! -e "DSI_Sample_ProbeAnalysis.log" && (! $autoVar && ! $autoFusion)){
    print "Analysis for Probes Start!\n";
    system("perl $S_Dir/Parallel_Run.pl $P_num PRO_ShellList.txt");
    system("touch DSI_Sample_ProbeAnalysis.log");
}

if (! -e "DSI_Sample_AnalysisVar.log" && (! $autoProbe && ! $autoFusion)){
    print "Analysis with BWA-VarScan Start!\n";
    system("perl $S_Dir/Parallel_Run.pl $P_num Var_ShellList.txt");
    system("touch DSI_Sample_AnalysisVar.log");
}

#if (! -e "DSI_Sample_TFusionAnalysis.log" && (! $autoVar && ! $autoProbe)){
#    print "Analysis for Fusion Start!\n";
#    system("perl $S_Dir/Parallel_Run.pl $P_num ShellList_Fusion.txt");
#    system("touch DSI_Sample_FusionAnalysis.log");
#}

if (! (-d $all_summ && -e $all_summ)){
    print "the directory for all samples summary file does not exist. Please check it.\n";
    exit;
} else {
    chdir("$all_summ");
    
    if (! -e "summary_all.sh"){
        &create_summary("Table_reports",$Data_Time);
    }    
    system("sh summary_all.sh 1> totalPivot.log 2 > totalPivot.err");
}

print "All sample analysis Done\n";

#### get probe information subroutine ####
my %Str = ();
sub get_probe{
    my $file=shift;
    my %hash=();

    open(IN,"$file")||die "Can't open the file $file !\n";
    my $line=<IN>;
    while(my $line=<IN>){
        chomp($line);
        my @line=split/\t/,$line;
        my $key=$line[4];
        my $value=$line[8]."\t".$line[0].":".$line[9];
        $Primer{$key}=$line[10];
        $hash{$key}=$value;
        $Str{$key}=$line[5];
    }
    close IN;
    return (%hash);
}


#### BWA- VarScan analysis subroutine ####

sub VarScan_Shell{
    open VSH, ">Var_ShellList.txt" or die "$!";

    # for each fq file
    foreach my $_ (@_){

        $_ =~ /^IonXpress_S(\d+)[\._]R_\S+\.R1.fastq.gz$/;
        my $Sample = "SampleS".$1;
        #$_=undef;
        $_ =~ /(IonXpress_.*[\._]R_\S+)\.R1.fastq.gz$/; 
        my $R1=$1;

        print VSH "$Sample-VA.sh\n";
        # file handle for pipeline per sample
        open OUTSH, ">$Sample-VA.sh" or die "$!";
    
        #make directories for the analysis results
        print OUTSH "mkdir $V_Dir/$Sample\n";
        print OUTSH "mkdir $V_Dir/$Sample/Step1QC\n";
        print OUTSH "mkdir $V_Dir/$Sample/Step2Alignment\n";
        print OUTSH "mkdir $V_Dir/$Sample/Step3Variant\n";
        print OUTSH "mkdir $V_Dir/$Sample/Results\n";

        print OUTSH "echo start pipeline at `date` \n";
        print OUTSH "cd $V_Dir/$Sample\n";  
        #print OUTSH "$soft{fastqc} -o $V_Dir/$Sample/Step1QC $P_Dir/$Sample/$R1.R1_Ontarget.fastq\n";
        #print OUTSH "$soft{fastqc} -o $V_Dir/$Sample/Step1QC $P_Dir/$Sample/$R1.R2_Ontarget.fastq\n";

        print OUTSH "cd $V_Dir/$Sample/Step1QC\n";
        #print OUTSH "ls $V_Dir/$Sample/Step1QC/*.zip|xargs -n1 unzip\n";
        ######Statistics of Fastq files with iTools

        print OUTSH "cd $V_Dir/$Sample/Step2Alignment\n";

        my $R2=$R1."sorted";    
        
        print OUTSH "ln -s $P_Dir/$Sample/$R1\.OntargetFilter.bam $V_Dir/$Sample/Step2Alignment/${R1}.sorted.bam\n";

        print OUTSH "samtools depth -d 2147483647 $V_Dir/$Sample/Step2Alignment/${R1}.sorted.bam >$V_Dir/$Sample/Step2Alignment/${R2}.deep\n";
        print OUTSH "samtools flagstat ${R1}.sorted.bam > ${R2}.alignment.txt\n";
    
        ######Call SNP and InDel
        print OUTSH "echo #####variant calling###at`date` \n";
        print OUTSH "cd $V_Dir/$Sample/Step3Variant\n";

        print OUTSH "cat $P_Dir/$Sample/bwa_*/*Errot.txt > $Sample\_Mutation_Error.xls\n";

        print OUTSH "samtools mpileup -A -d 1000000 -B -Q 0 -f $dbFile{refFa}  $V_Dir/$Sample/Step2Alignment/${R1}.sorted.bam > ${R2}.mpileup\n"; 

        #Call SNP: for each allele, only the SNP with highest variant frequency is called
        print OUTSH "java -jar $soft{varscan} mpileup2snp ${R2}.mpileup  --min-coverage 0 --min-reads2 2 --min-avg-qual $qualAvg -min-var-freq 0 --min-freq-for-hom 0.00001 --p-value 1 --strand-filter 2 --output-vcf 1 > ${R2}.snp.vcf\n"; 

        #Call InDel: for each allele, only the InDel with the highest variant frequency is called
        print OUTSH "java -jar $soft{varscan} mpileup2indel ${R2}.mpileup --min-coverage 0 --min-reads2 1 --min-avg-qual 20 -min-var-freq 0 --min-freq-for-hom 0.00001 --p-value 1 --strand-filter 2 --output-vcf 1 > ${R2}.indel.vcf\n"; 

        #Call SNP: for each allele, all the SNPs are called
        print OUTSH "java -jar $soft{varscan} pileup2snp ${R2}.mpileup --min-coverage 0 --min-reads2 2 --min-avg-qual $qualAvg -min-var-freq 0 --min-freq-for-hom 0.00001 --p-value 1 --strand-filter 2 --output-vcf 1 > ${R2}_pileup.snp.vcf\n";
       
        #Call INDEL: for each allele, all the indels are called
        print OUTSH "java -jar $soft{varscan} pileup2indel ${R2}.mpileup --min-coverage 0 --min-reads2 1 --min-avg-qual 20 -min-var-freq 0 --min-freq-for-hom 0.00001 --p-value 1 --strand-filter 2 --output-vcf 1 > ${R2}_pileup.indel.vcf\n";
 
        print OUTSH "perl $S_Dir/Geno_Alignment_QC.pl $V_Dir $Sample $bed_file $Bed_Dir/$U_bed>$V_Dir/$Sample/Results/$Sample.QC.xls\n";

        #print OUTSH "perl $S_Dir/snp_count.pl $V_Dir $V_Dir/snp.xls\n";
        #print OUTSH "perl $S_Dir/indel_count.pl $V_Dir $V_Dir/indel.xls\n";
        #print OUTSH "perl $S_Dir/get_Ref.pl $V_Dir $V_Dir/deep.xls\n";
        #print OUTSH "paste $V_Dir/snp.xls $V_Dir/indel.xls >$V_Dir/snp_indel.xls\n";
        #print OUTSH "Rscript $S_Dir/get_snp_indel_deep.R $V_Dir\n";
        #print OUTSH "echo end pipeline at `date` \n";

        print OUTSH "echo end pipeline at `date` \n";
        close OUTSH;
    }
    close VSH;
}

sub Probe_Shell{
    open PSH, ">PRO_ShellList.txt" or die "$!";

    foreach my $SP (@_){
    # for each fq file

        $SP =~ /^IonXpress_S(\d+)[\._]R_\S+\.R1.fastq.gz$/;
        my $Sample = "SampleS".$1;
        my $R3=$1;
        #$_=undef;
        $SP =~ /(IonXpress_.*[\._]R_\S+)\.R1.fastq.gz$/;
        my $R1=$1;

        print PSH "$Sample-PR.sh\n";
        # file handle for pipeline per sample
        open OUTSH, ">$Sample-PR.sh" or die "$!";

        #make directories for the analysis results

        print OUTSH "mkdir $P_Dir/$Sample\n";
        
        foreach my $E_Probe ( @{ $Sample_Probes{$SP} } ){
            print OUTSH "mkdir $P_Dir/$Sample/bwa_$E_Probe\n";
        }
        my $probe_name_txt = join( "\t", @{ $Sample_Probes{$SP} } );
        print OUTSH "echo $probe_name_txt >$P_Dir/$Sample/$Sample.probe_name.txt \n";
        print OUTSH "echo start pipeline at `date`\n";

        print OUTSH "$soft{fastp} -i $FQ/$R1.R1.fastq.gz -o $P_Dir/$R1.fastp.R1.fastq.gz -I $FQ/$R1.R2.fastq.gz -O $P_Dir/$R1.fastp.R2.fastq.gz\n";
        print OUTSH "$soft{cutadapt} -a CTGTCTCTTATACACATCTCCGAGCCCACGAGAC $P_Dir/$R1.fastp.R1.fastq.gz -o $P_Dir/$Sample/cut_$R1.R1.fastq\n";
        print OUTSH "$soft{cutadapt} -a CTGTCTCTTATACACATCTGACGCTGCCGACGA $P_Dir/$R1.fastp.R2.fastq.gz -o $P_Dir/$Sample/cut_$R1.R2.fastq\n";
        #print OUTSH "$soft{fastqc} -o $P_Dir/$Sample $FQ/$R1.R1.fastq.gz\n";
        #print OUTSH "$soft{fastqc} -o $P_Dir/$Sample $FQ/$R1.R2.fastq.gz\n";

        ##########################1
        foreach my $E_Probe ( @{ $Sample_Probes{$SP} } ){
            print OUTSH "cd $P_Dir/$Sample\n";
            my $PRE_FN = $R1.$E_Probe;

            my $R4="UN_$E_Probe.S".$R3;
            my $R5="biotin_$E_Probe.S".$R3;
            my @probe_info = split(/\t/, $Probes{$E_Probe});
            my $probe_seq = $probe_info[0];
            my $probe_length = length($probe_seq);
            my $probe_region = $probe_info[1];

            #if ($cutad) {
            #    print OUTSH "$soft{cutadapt}  -g ^$probe_seq --untrimmed-output $R4.R1.fastq cut_$R1.R1.fastq> $R5.R1.fastq\n";
            #    print OUTSH "perl $S_Dir/delete11.pl $P_Dir/$Sample/$R4.R1.fastq cut_$R1.R1.fastq $PRE_FN.R1.fastq\n";
            #} else {           
            #    print OUTSH "$soft{cutadapt}  -g ^$probe_seq --untrimmed-output $R4.R1.fastq $P_Dir/$R1.fastp.R1.fastq.gz> $R5.R1.fastq\n";
            #    print OUTSH "perl $S_Dir/delete11.pl $P_Dir/$Sample/$R4.R1.fastq $P_Dir/$R1.fastp.R1.fastq.gz $PRE_FN.R1.fastq\n";
            #}
            #if ($cutad) {
            #    print OUTSH "perl $S_Dir/Get_FastqID.pl $PRE_FN.R1.fastq cut_$R1.R2.fastq $PRE_FN.R2.fastq\n";
            #} else {
            #    print OUTSH "$soft{cutadapt}  -a $probe_seq --untrimmed-output $R4.R2.fastq $P_Dir/$R1.fastp.R2.fastq.gz> $R5.R2.fastq\n";
            #    print OUTSH "perl $S_Dir/delete11.pl $P_Dir/$Sample/$R4.R2.fastq $P_Dir/$R1.fastp.R2.fastq.gz $PRE_FN.R2.fastq\n";
            #}
            print OUTSH "$soft{cutadapt} --pair-filter=first -g ^$probe_seq --action=none --untrimmed-output /dev/null --untrimmed-paired-output /dev/null -o $PRE_FN.R1.fastq -p $PRE_FN.R2.fastq cut_$R1.R1.fastq cut_$R1.R2.fastq\n";

            print OUTSH "cd $P_Dir/$Sample/bwa_$E_Probe\n";
            print OUTSH "cp $P_Dir/$Sample/$PRE_FN.R1.fastq $P_Dir/$Sample/bwa_$E_Probe\n";
            print OUTSH "cp $P_Dir/$Sample/$PRE_FN.R2.fastq $P_Dir/$Sample/bwa_$E_Probe\n";
            #print OUTSH "$soft{fastqc} -o $P_Dir/$Sample/bwa_$E_Probe $P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.R1.fastq\n";
            #print OUTSH "$soft{fastqc} -o $P_Dir/$Sample/bwa_$E_Probe $P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.R2.fastq\n";
            print OUTSH "$soft{iTools} Fqtools stat -minBaseQ ! -InFq  $P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.R1.fastq -InFq  $P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.R2.fastq -OutStat $P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.GC.stat\n";
            #print OUTSH "/thinker/storage/Software/fastp -i $P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.R1.fastq -I $P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.R2.fastq -o $P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.umi.R1.fastq -O $P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.umi.R2.fastq -U --umi_loc=read2 --umi_len=15\n";
            print OUTSH "perl $S_Dir/Get_UMI.pl $P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.R2.fastq $P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.R1.fastq $P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.umi.R2.fastq $P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.umi.R1.fastq\n";
            print OUTSH "$soft{bwa} mem -M -R \"\@RG\\tID:$label{group}\\tSM:$label{sample}\\tPL:$label{platform}\" -t 12 $dbFile{bwaIndex} $P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.umi.R1.fastq $P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.umi.R2.fastq>$P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.sam\n";
            #print OUTSH "$soft{bwa} mem -M -R \"\@RG\\tID:$label{group}\\tSM:$label{sample}\\tPL:$label{platform}\" -t 12  $dbFile{bwaIndex} $P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.R1.fastq $P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.umi.R2.fastq>$P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.sam\n";
            print OUTSH "java -jar $soft{sortSam} SortSam INPUT=$P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.sam  OUTPUT=$P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.sorted.sam SORT_ORDER=coordinate\n";
            print OUTSH "samtools view -bS $P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.sorted.sam > $P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.sorted.bam\n";
            
            
            print OUTSH "java -jar $soft{buildIndex} BuildBamIndex I=$P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.sorted.bam\n";

            my $RS3="S".$R3."$E_Probe";
            print OUTSH "samtools depth -d 2147483647 $P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.sorted.bam >$RS3.deep\n";
            print OUTSH "#! \/bin\/sh\n";
            print OUTSH "if test -s $RS3.deep; then \n";
            print OUTSH "continue\n";
            print OUTSH "else\n";
            print OUTSH "echo \"chr\t1\t0\">>$RS3.deep\n";
            print OUTSH "fi\n";
            #print OUTSH "python $S_Dir/Calculation_Ontarget.py $E_Probe $Bed_Dir/Probe-information.txt $Sample $RS3.deep Ontarget\_$Sample\_$E_Probe.txt\n";

            print OUTSH "samtools flagstat $P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.sorted.bam > $PRE_FN.alignment.txt\n";
            print OUTSH "perl $S_Dir/Geno_Alignment_QC_probe.pl $P_Dir $Sample $bed_file $Bed_Dir/$U_bed bwa_$E_Probe>$P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.QC.xls\n";
            #############################################################################################
            print OUTSH "samtools view -b $P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.sorted.bam $probe_region > $PRE_FN.hg19.ontarget.sorted.bam\n";
            print OUTSH "java -jar $soft{samToFastq} SamToFastq I=$P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.hg19.ontarget.sorted.bam F=$PRE_FN.R1.hg38.ontarget.sorted.fastq F2=$PRE_FN.R2.hg38.ontarget.sorted.fastq\n";


            ########################################################################################
            print OUTSH "samtools view -h $PRE_FN.hg19.ontarget.sorted.bam > $PRE_FN.hg19.ontarget.sorted.sam\n";
            print OUTSH "samtools view -h -f 128 $PRE_FN.hg19.ontarget.sorted.bam > $PRE_FN.hg19.ontargetR2.sorted.sam\n";
            print OUTSH "python $S_Dir/LastBase_Mismatch.py $Bed_Dir/ontargetBase.txt $PRE_FN.hg19.ontargetR2.sorted.sam $Str{$E_Probe} $PRE_FN.hg19.ontarget.sorted.sam $PRE_FN\_UnuniqOntarget.sam $PRE_FN\_Ununiq.txt\n";
            #########################################################################################



            ########remove SelfLink
            print OUTSH "perl $S_Dir/Remove_SelfLink.pl $PRE_FN.R1.hg38.ontarget.sorted.fastq $PRE_FN.R2.hg38.ontarget.sorted.fastq $probe_length $PRE_FN.ontarget.sorted.R1.fastq $PRE_FN.SelfLink.R1.fastq $PRE_FN.ontarget.sorted.R2.fastq $PRE_FN.SelfLink.R2.fastq\n";

            print OUTSH "samtools view -bf 4 $P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.sorted.bam > $PRE_FN.unaligned.bam\n";
            print OUTSH "java -jar $soft{samToFastq} SamToFastq I=$PRE_FN.unaligned.bam F=$PRE_FN.R1.unaligned.fastq F2=$PRE_FN.R2.unaligned.fastq\n";
            print OUTSH "samtools view -bF 4 $P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.sorted.bam > $PRE_FN.reference.bam\n";
            print OUTSH "java -jar $soft{samToFastq} SamToFastq I=$PRE_FN.reference.bam F=$PRE_FN.R1.reference.fastq F2=$PRE_FN.R2.reference.fastq\n";
            print OUTSH "perl $S_Dir/delete11.pl $P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.R1.hg38.ontarget.sorted.fastq $P_Dir/$Sample/bwa_$E_Probe/$PRE_FN.R1.reference.fastq $PRE_FN.R1.offtarget.fastq\n";

            my $TrueSeq = $Primer{$E_Probe};
            my $NewLen = length($probe_seq) + 4;
            print OUTSH "perl $S_Dir/Filter_MismatchReads.pl $PRE_FN.ontarget.sorted.R1.fastq $NewLen $TrueSeq $PRE_FN.ontarget.sorted.R2.fastq $PRE_FN.OntargetA.sorted.R1.fastq $PRE_FN.OntargetA.sorted.R2.fastq\n";
            print OUTSH "perl $S_Dir/Remove_15bp.pl $PRE_FN.OntargetA.sorted.R2.fastq $PRE_FN.OntargetA.sorted.R1.fastq $PRE_FN.Ontarget.sorted.R2.fastq $PRE_FN.Ontarget.sorted.R1.fastq\n";

            print OUTSH "java -Xmx8G -jar $soft{picard} FastqToSam FASTQ=$PRE_FN.Ontarget.sorted.R1.fastq FASTQ2=$PRE_FN.Ontarget.sorted.R2.fastq OUTPUT=$PRE_FN.uBAM READ_GROUP_NAME=test SAMPLE_NAME=$Sample LIBRARY_NAME=test PLATFORM_UNIT=NavoSeq PLATFORM=illumina RUN_DATE=`date --iso-8601=seconds`\n";
            print OUTSH "java -jar $soft{fgbio} ExtractUmisFromBam --input=$PRE_FN.uBAM --output=$PRE_FN.umi.uBAM --read-structure=1M+T 15M+T --single-tag=RX --molecular-index-tags=ZA ZB\n";
            print OUTSH "samtools fastq  $PRE_FN.umi.uBAM | $soft{bwa} mem -t 8 -p $dbFile{bwaIndex} /dev/stdin | samtools view -b > $PRE_FN.umi.BAM\n";
            print OUTSH "java -Xmx8G -jar $soft{picard} MergeBamAlignment R=$dbFile{bwaIndex} UNMAPPED_BAM=$PRE_FN.umi.uBAM ALIGNED_BAM=$PRE_FN.umi.BAM O=$PRE_FN.umi.merged.BAM CREATE_INDEX=true MAX_GAPS=-1 ALIGNER_PROPER_PAIR_FLAGS=true VALIDATION_STRINGENCY=SILENT SO=coordinate ATTRIBUTES_TO_RETAIN=XS\n";
            print OUTSH "java -jar $soft{fgbio} GroupReadsByUmi --input=$PRE_FN.umi.merged.BAM --output=$PRE_FN.umi.group.BAM --strategy=Identity --min-map-q=20 --edits=0 --raw-tag=RX\n";
            print OUTSH "samtools view $PRE_FN.umi.group.BAM > $PRE_FN.umi.group.sam\n";
            print OUTSH "java -jar $soft{fgbio} CallMolecularConsensusReads --min-reads=2 --min-input-base-quality=10 --input=$PRE_FN.umi.group.BAM --output=$PRE_FN.consensus.uBAM\n";
            print OUTSH "samtools fastq $PRE_FN.consensus.uBAM | $soft{bwa} mem -t 8 -p $dbFile{bwaIndex}  /dev/stdin | samtools view -b > $PRE_FN.consensus.BAM\n";
            print OUTSH "java -Xmx8G -jar $soft{picard} MergeBamAlignment R=$dbFile{bwaIndex} UNMAPPED_BAM=$PRE_FN.consensus.uBAM ALIGNED_BAM=$PRE_FN.consensus.BAM O=$PRE_FN.consensus.merge.BAM CREATE_INDEX=true MAX_GAPS=-1 ALIGNER_PROPER_PAIR_FLAGS=true VALIDATION_STRINGENCY=SILENT SO=coordinate ATTRIBUTES_TO_RETAIN=XS\n";
            print OUTSH "java -jar $soft{fgbio} FilterConsensusReads --input=$PRE_FN.consensus.merge.BAM --output=$PRE_FN.consensus.merge.filter.BAM --ref=$dbFile{bwaIndex} --min-reads=1 --max-read-error-rate=0.05 --max-base-error-rate=0.1 --min-base-quality=10 --max-no-call-fraction=0.20\n";
            print OUTSH "java -jar $soft{fgbio} ClipBam --input=$PRE_FN.consensus.merge.filter.BAM --output=$PRE_FN.consensus.merge.filter.clip.BAM --ref=$dbFile{bwaIndex} --clip-overlapping-reads=true\n";
            print OUTSH "samtools view -h $PRE_FN.consensus.merge.filter.clip.BAM > $PRE_FN.consensus.merge.filter.clip.sam\n";
            print OUTSH "perl $S_Dir/Filter_5Solf.pl $PRE_FN.consensus.merge.filter.clip.sam $PRE_FN.consensus.merge.filter5.clip.sam\n";
            ######去除21bp的Softclip  reads
            print OUTSH "python $S_Dir/Filter_6Softclip.py $PRE_FN.consensus.merge.filter5.clip.sam $PRE_FN.consensus.merge.filter6.clip.sam\n";
            print OUTSH "perl $S_Dir/Change_samID.pl $PRE_FN.consensus.merge.filter6.clip.sam $E_Probe $PRE_FN.umi.group.sam $PRE_FN.consensus.merge.clip.Filter.sam\n";

            print OUTSH "samtools view -bS $PRE_FN.consensus.merge.clip.Filter.sam > $PRE_FN.consensus.merge.filter.clip.Filter.bam\n";
            print OUTSH "java -jar $soft{buildIndex} BuildBamIndex I=$PRE_FN.consensus.merge.filter.clip.Filter.bam\n";
           
            #################LastBase突变
            print OUTSH "samtools view -b $PRE_FN.consensus.merge.filter.clip.Filter.bam $probe_region > $PRE_FN.consensus.merge.filter.target.bam\n";
            print OUTSH "samtools view -h -f 128 $PRE_FN.consensus.merge.filter.target.bam > $PRE_FN.consensus.merge.filter.clip.Filter.R2.sam\n";
            print OUTSH "python $S_Dir/LastBase_Mismatch.py $Bed_Dir/ontargetBase.txt $PRE_FN.consensus.merge.filter.clip.Filter.R2.sam $Str{$E_Probe} $PRE_FN.consensus.merge.clip.Filter.sam $PRE_FN\_Ontarget.sam $PRE_FN\_Errot.txt\n";
            print OUTSH "samtools view -bS -h $PRE_FN\_Ontarget.sam > $PRE_FN\_Ontarget.bam\n";
            print OUTSH "samtools index $PRE_FN\_Ontarget.bam\n";

            print OUTSH "java -jar $soft{samToFastq} SamToFastq I=$PRE_FN.consensus.merge.filter.clip.Filter.bam F=$PRE_FN.clip.umi.R1.fastq F2=$PRE_FN.clip.umi.R2.fastq\n";
            #print OUTSH "perl $S_Dir/Change_FastqID.pl $PRE_FN.clip.umiuniq.R1.fastq $PRE_FN.clip.umiuniq.R2.fastq $PRE_FN.umi.group.sam $E_Probe $PRE_FN.clip.umi.R1.fastq $PRE_FN.clip.umi.R2.fastq\n";

        }
            ##############################################################################################
        print OUTSH "mkdir $P_Dir/$Sample/MergeBam\n";
        print OUTSH "cd $P_Dir/$Sample/MergeBam\n";
        print OUTSH "ln -s $P_Dir/$Sample/bwa_*/*consensus.merge.filter.BAM .\n";
        print OUTSH "samtools merge $P_Dir/$Sample/$R1\.OntargetFilter.bam *consensus.merge.filter.BAM\n";
        print OUTSH "java -jar $soft{buildIndex} BuildBamIndex I=$P_Dir/$Sample/$R1\.OntargetFilter.bam\n";
        print OUTSH "samtools view -h $P_Dir/$Sample/$R1\.OntargetFilter.bam > $P_Dir/$Sample/$R1\.OntargetFilter.sam\n";
        print OUTSH "python $S_Dir/Get_Error.py $P_Dir/$Sample/$R1\.OntargetFilter.sam $P_Dir/$Sample/$R1\.OntargetFilterFinal.sam\n";
        print OUTSH "samtools view -bS -h $P_Dir/$Sample/$R1\.OntargetFilterFinal.sam > $P_Dir/$Sample/$R1\.OntargetFilterFinal.bam\n";
        print OUTSH "java -jar $soft{buildIndex} BuildBamIndex I=$P_Dir/$Sample/$R1\.OntargetFilterFinal.bam\n";

        print OUTSH "cd $P_Dir/$Sample\n";
        print OUTSH "cat $P_Dir/$Sample/bwa_*/*Errot.txt > $Sample\_Mutation_Error.xls\n";
        print OUTSH "$soft{igvtools} count -w 1 --bases --minMapQuality 30 $P_Dir/$Sample/$R1\.OntargetFilterFinal.bam $Sample.uniq.wig $dbFile{bwaIndex}\n";
        print OUTSH "python $S_Dir/Change_Wig.py $Bed_Dir/ontargetBase.txt $Sample.uniq.wig $Sample\_Mutation_Error.xls $Bed_Dir/Probe-information.txt $Sample.uniq.wig.txt\n";
        print OUTSH "python $S_Dir/Get_Base_AF.py $Sample.uniq.wig.txt $Sample.uniq.wigAF.txt\n";
        print OUTSH "python $S_Dir/Error_Rate.py $Sample.uniq.wigAF.txt $Sample.uniq.wig.Result.txt $Sample\n";

        print OUTSH "mkdir $P_Dir/$Sample/MergeBam2\n";
        print OUTSH "cd $P_Dir/$Sample/MergeBam2\n";
        print OUTSH "ln -s $P_Dir/$Sample/bwa_*/*hg19.ontarget.sorted.bam .\n";
        print OUTSH "samtools merge $P_Dir/$Sample/$R1\.UnuniqOntargetFilter.bam *hg19.ontarget.sorted.bam\n";
        print OUTSH "java -jar $soft{buildIndex} BuildBamIndex I=$P_Dir/$Sample/$R1\.UnuniqOntargetFilter.bam\n";
        print OUTSH "cd $P_Dir/$Sample\n";
        print OUTSH "cat $P_Dir/$Sample/bwa_*/*Ununiq.txt > $Sample\_Ununiq_Error.xls\n";
        print OUTSH "$soft{igvtools} count -w 1 --bases --minMapQuality 30 $P_Dir/$Sample/$R1\.UnuniqOntargetFilter.bam $Sample.Ununiq.wig $dbFile{bwaIndex}\n";
        print OUTSH "python $S_Dir/Change_Wig.py $Bed_Dir/ontargetBase.txt $Sample.Ununiq.wig $Sample\_Ununiq_Error.xls $Bed_Dir/Probe-information.txt $Sample.Ununiq.wig.txt\n";
        print OUTSH "python $S_Dir/Get_Base_AF.py $Sample.Ununiq.wig.txt $Sample.Ununiq.wigAF.txt\n";
        print OUTSH "python $S_Dir/Error_Rate.py $Sample.Ununiq.wigAF.txt $Sample.Ununiq.wig.Result.txt $Sample\n";


        print OUTSH "cd $P_Dir\n";
        
        foreach my $P ( @{ $Sample_Probes{$SP} } ){
        
            my $Fastq_P = $R1.$P;
            print OUTSH "wc -l $P_Dir/$Sample/$Fastq_P.R1.fastq >>$P_Dir/$R3.txt\n";
            #print OUTSH "echo '\n' >>$Dir/$R3.txt\n";
            
            #print OUTSH "sort $Dir/$R3.txt | uniq >$Dir/$R3.rm.txt\n";
            #print OUTSH "awk '!a[$0]++' $Dir/$R3.txt >$Dir/$R3.rm.txt\n";
        }
        
        ##############################################################################################
        
        foreach my $P ( @{ $Sample_Probes{$SP} } ){
            my $Fastq_P = $R1.$P;
            print OUTSH "wc -l $P_Dir/$Sample/bwa_$P/$Fastq_P.Ontarget.sorted.R1.fastq >>$P_Dir/$R3.txt\n";
        }
        foreach my $P ( @{ $Sample_Probes{$SP} } ){
            my $Fastq_P = $R1.$P;
            if(-e "$P_Dir/$Sample/bwa_$P/$Fastq_P.ontarget.sorted.R1.fastq"){
                print OUTSH "wc -l $P_Dir/$Sample/bwa_$P/$Fastq_P.ontarget.sorted.R1.fastq >> $P_Dir/$R3.txt\n";
            }else{
                print OUTSH "touch $P_Dir/$Sample/bwa_$P/$Fastq_P.ontarget.sorted.R1.fastq\n";
                print OUTSH "wc -l $P_Dir/$Sample/bwa_$P/$Fastq_P.ontarget.sorted.R1.fastq >> $P_Dir/$R3.txt\n";
            }
        }
        
        foreach my $P ( @{ $Sample_Probes{$SP} } ){
            my $Fastq_P = $R1.$P;
            if(-e "$P_Dir/$Sample/bwa_$P/$Fastq_P.SelfLink.R1.fastq"){
                print OUTSH "wc -l $P_Dir/$Sample/bwa_$P/$Fastq_P.SelfLink.R1.fastq >> $P_Dir/$R3.txt\n";
            }else{
                print OUTSH "touch $P_Dir/$Sample/bwa_$P/$Fastq_P.SelfLink.R1.fastq\n";
                print OUTSH "wc -l $P_Dir/$Sample/bwa_$P/$Fastq_P.SelfLink.R1.fastq >> $P_Dir/$R3.txt\n";
            }
        }

        foreach my $P ( @{ $Sample_Probes{$SP} } ){
            my $Fastq_P = $R1.$P;
            if(-e "$P_Dir/$Sample/bwa_$P/$Fastq_P.clip.umi.R1.fastq"){
                print OUTSH "wc -l $P_Dir/$Sample/bwa_$P/$Fastq_P.clip.umi.R1.fastq >> $P_Dir/$R3.txt\n";
            }else{
                print OUTSH "touch $P_Dir/$Sample/bwa_$P/$Fastq_P.clip.umi.R1.fastq\n";
                print OUTSH "wc -l $P_Dir/$Sample/bwa_$P/$Fastq_P.clip.umi.R1.fastq >> $P_Dir/$R3.txt\n";
            }
        }

    
        ##############################################################################################

        print OUTSH "zcat $Out_Dir/Fastq/$R1.R1.fastq.gz | wc -l >>$P_Dir/$R3.txt\n";

        print OUTSH "perl $S_Dir/Reads_corr_Probes.pl $P_Dir/$R3.txt $P_Dir/$Sample/$Sample.probe_name.txt $P_Dir/S.$R3.out\n";
    
        ##############################################################################################
        
        #foreach my $P ( @{ $Sample_Probes{$SP} } ) {
        #    my $RP3 = "S".$R3."$P";
        #    print OUTSH "Rscript $S_Dir/Chromosome_dep.R $P_Dir/$Sample/bwa_$P $RP3\n";
        #    print OUTSH "Rscript $S_Dir/chromosome.R $P_Dir/$Sample/bwa_$P $RP3\n";
        #}

        ##############################################################################################
        print OUTSH "echo end pipeline at `date` \n";

        close OUTSH;
    }
    close PSH;
}

sub Fusion_shell{
    open TSH, ">ShellList_Fusion.txt" or die "$!";
    foreach my $_ (@_){

       $_ =~ /^IonXpress_(\d+)[\._]R_\S+\.R1.fastq$/;
       my $Sample = $1;
       #$_=undef;
       #my $R1="IonXpress_".$Sample."-removelength";
       $_ =~ /(IonXpress_.*[\._]R_\S+)\.R1.fastq$/;
       my $R2=$1;

       print TSH "$Sample-fusion.sh\n";
       # file handle for pipeline per sample
       open SHOUT, ">$Sample-fusion.sh" or die "$!";

       #print SHOUT "mkdir $T_Dir/$Sample\n";

       print SHOUT "echo start pipeline at `date` \n";
       print SHOUT "cd $T_Dir\n";
       print SHOUT "/home/raomingming/anaconda3/bin/python3 $S_Dir/PFSF.py -c $S_Dir/test_op.yaml -s $Sample -i $FQ/${R2}.R1.fastq 1> $Sample\_analysis.log 2>$Sample\_analysis.err\n";
       #print SHOUT "perl $S_Dir/get_info.pl $T_Dir/Fusion_Analysis_$Sample/All_points.txt $T_Dir/Fusion_Analysis_$Sample/Aln_ALK_$Sample.sam $T_Dir/Fusion_Analysis_$Sample $Sample\n";
       #print SHOUT "perl $S_Dir/CalculateReads.pl $T_Dir/Fusion_Analysis_$Sample $T_Dir/Fusion_Analysis_$Sample/Aln_ALK_$Sample.sam $Sample $T_Dir/Fusion_Analysis_$Sample/Fusion_calculate_$Sample\.txt\n";
       print SHOUT "python $S_Dir/Plot_fusions.py -rd $T_Dir/Fusion_Analysis_$Sample -sn $Sample\n";
       print SHOUT "perl $S_Dir/Computational_fusion_ratio.pl -a $T_Dir/Fusion_Analysis_$Sample/All_points.txt -s $T_Dir/Fusion_Analysis_$Sample/Aln_ALK_$Sample.sam -i $T_Dir/Fusion_Analysis_$Sample -c $Sample -o $T_Dir/Fusion_Analysis_$Sample/Fusion_calculate_$Sample\.txt\n";
       print SHOUT "Rscript $S_Dir/get_fusion_result.R $T_Dir/Fusion_Analysis_$Sample $T_Dir/Fusion_Analysis_$Sample/All_points.txt $T_Dir/Fusion_Analysis_$Sample/Fusion_calculate_$Sample\.txt $Bed_Dir/Fusions-fa.file TRUE\n";
       print SHOUT "echo end pipeline at `date` \n";
       close SHOUT;
    }
    close TSH;
}

#####  Subroutines  #####

sub get_sample{
    my $listFile = shift;
    my %Sample_h = ();

    my $s_name;
    open(LISTF , "<", $listFile) or die "Error: Open file: $listFile error !\n $!\n";
    while (<LISTF>){
    chomp;
    $s_name = (split/\t/, $_)[0];
    my @s_probes = (split/,/, (split/\t/, $_)[1]);
    $Sample_h{$s_name} = \@s_probes;
    }
    close LISTF;
    return (%Sample_h);
}
    
#Rscript 1_22Chromosome.R  have been changed to Chromosome_dep.R
#Perl script 1.pl have been changed to Reads_corr_Probes.pl

sub create_summary{
    my $outSumD = shift;
    my $Data_Time=shift;
    open (SummA, ">" , "summary_all.sh") or die "$!";
    print SummA "if [ ! -d \"$outSumD\" ]\nthen\n    mkdir -p $outSumD\nfi\n";
    print SummA "chmod -R 0777 $outSumD\n"; 
    print SummA "cd $outSumD\n\n";
    print SummA "for i in `ls $V_Dir`; do awk \'\!a[\$1\"\\t\"\$2\"\\t\"\$3\"\\t\"\$4]++' $V_Dir/\$i/Step3Variant/*pileup.snp.vcf > $V_Dir/\$i/Step3Variant/\$i-N.vcf; done\n";    

    print SummA "perl $S_Dir/snp_indel.pl -v $V_Dir -s $Bed_Dir/SNV.txt -i $Bed_Dir/Indel.txt -c $Bed_Dir/Complex_Input.txt -m Middle_snp.xls -e $P_Dir -o snp_indel_frequency.xls\n";
    print SummA "python $S_Dir/Transposition_SNV.py snp_indel_frequency.xls Snp_Indel_Frequency.xls\n";
    print SummA "for i in `find ../ -name \"S*out\"`; do     cat \${i} >> Sample_probes_temp.xls; done\n";
    print SummA "sort -k 1 Sample_probes_temp.xls | uniq -w 11 > Sample_uprobe.xls\n";
    print SummA "perl $S_Dir/Sample_Probestats_new.pl Sample_uprobe.xls Probe_Stats.txt\n";
    #print SummA "python $S_Dir/Sample_Probestats_new.py -i ../ \n";
    print SummA "perl $S_Dir/change_probe_head.pl Probe_Stats.txt\n";
    print SummA "Rscript $S_Dir/get_mean_ontargetreads.R ./ Probe_Stats_$Data_Time\n";
    #print SummA "perl $S_Dir/Conversion_probe_format.pl Probe_Stats_$Data_Time\_Final.xls $Bed_Dir/Probe-information.txt Probe_machine_learning.txt\n";
    print SummA "python $S_Dir/Transposition_Probe.py Probe_Stats_$Data_Time\_Final.xls Probe_Stats_$Data_Time\_FinalTrs.xls\n";

    print SummA "for i in `find ../ -name \"Sample*QC.xls\"`; do     cat \${i} >> Sample_QC_u.xls; done\n";
    print SummA "sort -k 1 -r Sample_QC_u.xls | uniq -w 10 > Sample_AllQC_u.xls\n";
   
    print SummA "sed \'s/Sample//g\' Snp_Indel_Frequency.xls > Snp_Indel_Frequency_Finals.xls\n";
    print SummA "sed \'s/Sample/S/g\' Probe_Stats_$Data_Time\_Final.xls > Probe_Stats_$Data_Time\_Finals.xls\n";
 
    print SummA "Rscript $S_Dir/plot_p1_Bar.R Sample_AllQC_u.xls QC\n";

    close SummA;
}

my ($Sec,$Min,$Hour,$Day,$Mon,$Year,$Wday,$Yday,$Isdst) = localtime();
my $Year_t = $Year + 1900;
my $MONTH = $Mon + 1;
my $Months = (sprintf "%02d", $MONTH);
print $Year_t."-".$Months."-".$Day." ".$Hour.":".$Min.":".$Sec."\n";


