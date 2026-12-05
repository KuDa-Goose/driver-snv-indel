#!/usr/bin/env python
# -*- coding: UTF-8 -*-

from collections import defaultdict
import os, re
import sys

def Get_Error(InFile, OutFile):

    InF = open(InFile, 'r')
    OutF = open(OutFile, 'w')

    for line in InF:
        if line.startswith("@"):
            OutF.write(line)
        else:
            lines = line.strip().split("\t")
            str_count = 0
            for i in lines[12]:
                if i == "A" or i == "T" or i == "C" or i == "G" or i == "a" or i == "t" or i == "c" or i == "g":
                    str_count += 1
            if str_count >= 5:
                continue
            else:
                OutF.write(line)


InputFile = sys.argv[1]
OutputFile = sys.argv[2]
Get_Error(InputFile, OutputFile)
