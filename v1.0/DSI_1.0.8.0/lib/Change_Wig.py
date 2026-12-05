#!/usr/bin/env python
# -*- coding: UTF-8 -*-

from collections import defaultdict
import sys
import re

Pat = re.compile("chrom=(\w+) ")

def Get_RefBase(InFile):

    InF = open(InFile, 'r')
    RefDict = defaultdict(dict)

    for line in InF:
        lines = line.strip().split("\t")
        Base = lines[2].upper()
        RefDict[lines[0] + "\t" + lines[1]] = Base

    return RefDict


def Error_Pos(InError):

    InE = open(InError, 'r')
    EDict = {}

    for line in InE:
        lines = line.strip().split("\t")
        Error = lines[0] + "\t" + lines[1] + "\t" + lines[2]
        EDict[Error] = int(EDict.get(Error, 0)) + 1

    return EDict

def Sum(slist):
    s = 0
    for i in slist:
        s+=float(i)
    return s

def Probe(InProbe):

    InP = open(InProbe, 'r')
    ProbeD = defaultdict(dict)

    for line in InP:
        if line.startswith("Chr"):
            continue
        else:
            lines = line.strip().split("\t")
            for P in range(int(lines[1]), int(lines[2]) + 1):
                ProbeD[lines[0] + "\t" + str(P)] = 1

    return ProbeD

def Change_Wig(InWig, PosD, ErrD, PD, OutFile):

    InW = open(InWig, 'r')
    OutF = open(OutFile, 'w')
    CountD = defaultdict(dict)
    Base = ["A", "C", "G", "T", "N", "DEL", "INS"]
    Pos = {"A" : 1, "C" : 2, "G" : 3, "T" : 4}

    OutF.write("Chr\tPos\tA\tC\tG\tT\tN\tDEL\tINS\tRef\n")

    for Line in InW:
        if Line.startswith("variableStep"):
            Chr = re.findall(Pat, Line)
        elif Line[0].isdigit():
            Lines = Line.strip().split("\t")
            Position = Chr[0] + "\t" + Lines[0]
            if Position in PosD:
                RefMut = Lines[int(Pos[PosD[Position]])]
                AllMut = Sum(Lines[1:])
                AF = float(RefMut)/float(AllMut)
            else:
                AF = 0
            if Position in PosD and AF >= 0.95 and Position not in PD:
                CountD[Chr[0] + "\t" + Lines[0]]["A"] = Lines[1]
                CountD[Chr[0] + "\t" + Lines[0]]["C"] = Lines[2]
                CountD[Chr[0] + "\t" + Lines[0]]["G"] = Lines[3]
                CountD[Chr[0] + "\t" + Lines[0]]["T"] = Lines[4]
                CountD[Chr[0] + "\t" + Lines[0]]["N"] = Lines[5]
                CountD[Chr[0] + "\t" + Lines[0]]["DEL"] = Lines[6]
                CountD[Chr[0] + "\t" + Lines[0]]["INS"] = Lines[7]
            else:
                continue
        else:
            continue

    for Mut in CountD:
        BaseC = ''
        for B in Base:
            Key = Mut + "\t" + B
            if Key in ErrD:
                MutCount = float(CountD[Mut][B]) - float(ErrD[Key])
            else:
                MutCount = float(CountD[Mut][B])
            BaseC = BaseC + "\t" + str(MutCount)
        OutF.write(Mut + BaseC + "\t" + PosD[Mut] + "\n")



InputFile = sys.argv[1]
InputWig = sys.argv[2]
InputError = sys.argv[3]
InputProbe = sys.argv[4]
OutputFile = sys.argv[5]
PosDict = Get_RefBase(InputFile)
ErrorD = Error_Pos(InputError)
PDict = Probe(InputProbe)
Change_Wig(InputWig, PosDict, ErrorD, PDict, OutputFile)


