#!/usr/bin/python3

import sys
import b6

FN = sys.argv[1]
E = float(sys.argv[2])

LabelToLine = {}
LabelToE = {}

def OnRec():
	if b6.Evalue > E:
		return
	
	try:
		E2 = LabelToE[b6.QueryLabel]
	except:
		E2 = 999

	if E < E2:
		LabelToE[b6.QueryLabel] = E
		LabelToLine[b6.QueryLabel] = b6.Line

b6.ReadFileOnRec(FN, OnRec)

for Label in list(LabelToLine.keys()):
	print(LabelToLine[Label])
