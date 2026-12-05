#!/usr/bin/env python
# -*- coding: UTF-8 -*-

from collections import defaultdict
import sys
import re

Pat = re.compile("(\d+)[M|D]")
Sat = re.compile("(\d+)S")
IDdict = defaultdict(dict)

def Get_InputSam(InSam, OutSam):

    InS = open(InSam, 'r')
    OutS = open(OutSam, 'w')

    for line in InS:
        if line.startswith("@"):
            continue
        else:
            lines = line.strip().split("\t")
            P1_searchAll = Sat.findall(lines[5])
            SoftCL = sum([int(i) for i in P1_searchAll])
            if int(SoftCL) >= 21:
                IDdict[lines[0]]=1
            else:
                continue

    InS.seek(0)

    for Line in InS:
        if Line.startswith("@"):
            OutS.write(Line)
        else:
            Lines = Line.strip().split("\t")
            if Lines[0] in IDdict:
                continue
            else:
                OutS.write(Line)


InputSam = sys.argv[1]
OutputFile = sys.argv[2]
Get_InputSam(InputSam, OutputFile)
