#!/usr/bin/env python
# -*- coding: UTF-8 -*-

from collections import defaultdict
import sys
import re

def Sum(slist):
    s = 0
    for i in slist:
        s+=float(i)
    return s

def Count_Error_Rate(InFile, OutFile, InSample):

    InF = open(InFile, 'r')
    OutF = open(OutFile, 'w')
    OutF.write("Sample\tRef\tTotal\tA\tC\tG\tT\tN\tDEL\tINS\tA_Rate\tC_Rate\tG_Rate\tT_Rate\tN_Rate\tDEL_Rate\tINS_Rate\n")
    RefBase = ["A", "C", "G", "T"]
    Base = ["A", "C", "G", "T", "N", "DEL", "INS"]
    RefA = []
    RefC = []
    RefT = []
    RefG = []
    Count = defaultdict(dict)

    for line in InF:
        if line.startswith("Chr"):
            continue
        else:
            lines = line.strip().split("\t")
            if lines[9] == "A":
                All = Sum(lines[2:9])
                RefA.append(All)
            elif lines[9] == "C":
                All = Sum(lines[2:9])
                RefC.append(All)
            elif lines[9] == "G":
                All = Sum(lines[2:9])
                RefG.append(All)
            elif lines[9] == "T":
                All = Sum(lines[2:9])
                RefT.append(All)
            else:
                continue
            for i in range(7):
                Key = lines[9] + "\t" + Base[i]
                Count[Key] = float(Count.get(Key, 0)) + float(lines[i+2])

    for x in RefBase:
        CountA = ''
        if x == "A":
            CountA = "A" + "\t" + str(sum(RefA))
            Ref = sum(RefA)
        elif x == "C":
            CountA = "C" + "\t" + str(sum(RefC))
            Ref = sum(RefC)
        elif x == "G":
            CountA = "G" + "\t" + str(sum(RefG))
            Ref = sum(RefG)
        else:
            CountA = "T" + "\t" + str(sum(RefT))
            Ref = sum(RefT)
        for y in Base:
            key = x + "\t" + y
            CountA += "\t" + str(Count[key])
        for y in Base:
            key = x + "\t" + y
            Rate = str(round((float(Count[key])/float(Ref) * 100), 3)) + "%"
            CountA += "\t" + str(Rate)
        OutF.write(InSample + "\t" + CountA + "\n")


InputFile = sys.argv[1]
OutputFile = sys.argv[2]
InputSample = sys.argv[3]
Count_Error_Rate(InputFile, OutputFile, InputSample)
