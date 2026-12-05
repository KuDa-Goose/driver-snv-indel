#!/usr/bin/perl

$in=shift;

open(IN,"$in");
open(OUT,">Probe_Stats_2022_Jan_25_UMI.txt");while($line=<IN>){
    $line=~s/probe265_/ALK_f19-X5_/g;
    $line=~s/probe263_/ALK_f19-X3_/g;
    $line=~s/probe261_/ALK_f19-X2_/g;
    $line=~s/probe83_/MET_n13-1_/g;
    $line=~s/probe259_/EGFR_i18-4_/g;
    $line=~s/probe1_/ALK_f19-10_/g;
    $line=~s/probe8_/ALK_f19-9_/g;
    $line=~s/probe7_/ALK_f19-8_/g;
    $line=~s/probe6_/ALK_f19-7_/g;
    $line=~s/probe5_/ALK_f19-6_/g;
    $line=~s/probe4_/ALK_f19-5_/g;
    $line=~s/probe3_/ALK_f19-4_/g;
    $line=~s/probe14_/ALK_f19-n6_/g;
    $line=~s/probe13_/ALK_f19-n5_/g;
    $line=~s/probe12_/ALK_f19-n4_/g;
    $line=~s/probe9_/ALK_f19-n1_/g;
    $line=~s/probe16_/ALK_i20-1_/g;
    $line=~s/probe81_/MET_i14-1_/g;
    $line=~s/probe52_/EGFR_i21-2_/g;
    $line=~s/probe228_/EGFR_i20-5_/g;
    $line=~s/probe256_/EGFR_i20-4_/g;
    $line=~s/probe266_/EGFR_i19-3X_/g;
    $line=~s/probe206_/KRAS_i02-2_/g;
    print OUT $line;
}
close IN;
close OUT;
