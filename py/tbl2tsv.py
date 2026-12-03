#!/usr/bin/python3

import sys

FN = sys.argv[1]

# after n'th field output is space-separated not tab-separated !?
n = int(sys.argv[2])

LineNr = 0
WarningDone = False
for Line in open(FN):
	if Line.startswith('#'):
		continue
	LineNr += 1
	Fields = Line[:-1].split()
#	n = len(Fields)
	s = Fields[0]
	for Field in Fields[1:n]:
		s += "\t" + Field
	for Field in Fields[n:]:
		s += " " + Field
	print(s)
