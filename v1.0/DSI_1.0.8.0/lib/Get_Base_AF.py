#!/usr/bin/env python
# -*- coding: UTF-8 -*-

import os
import sys
import subprocess
from collections import defaultdict


def Sum(slist):
    s = 0
    for i in slist:
        s+=float(i)
    return s


def Analysis_Wig(InFile, OutFile):

    InF = open(InFile, 'r')
    OutF = open(OutFile, 'w')

    for line in InF:
        if line.startswith("Chr"):
            OutF.write(line.strip() + "\t" + "AllBase" + "\t" + "A%" + "\t" + "C%" + "\t" + "G%" + "\t" + "T%" + "\t" + "N%" + "\t" + "DEL%" + "\t" + "INS%" + "\n")
        else:
            lines = line.strip().split("\t")
            Reads = map(lambda x: max(float(x),0),lines[2:9])
            AllBase = Sum(Reads)
            Info = lines[0] + "\t" + lines[1]
            for i in lines[2:9]:
                if float(i) <= 2:      ########改成1就变成了去掉minreads2的值
                    Info += "\t" + "0.0"
                else:
                    Info += "\t" + str(i)
            AFInfo = ''
            for j in lines[2:9]:
                if float(j) <= 0:      ########改成1就变成了去掉minreads2的值
                    AFInfo += "\t" + "0%"
                else:
                    AFInfo += "\t" + str(round(float(j)/float(AllBase) * 100, 2)) + "%"
            OutF.write(Info + "\t" + lines[9] + "\t" + str(AllBase) + "\t" + AFInfo + "\n")


InputFile = sys.argv[1]
OutputFile = sys.argv[2]
Analysis_Wig(InputFile, OutputFile)

