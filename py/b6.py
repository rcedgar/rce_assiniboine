import sys
import progress

# qseqid Query Seq-id 1
# sseqid Subject Seq-id 2
# pident Percentage of identical matches 3
# length Alignment length 4
# mismatch Number of mismatches 5
# gapopen Number of gap openings 6
# qstart Start of alignment in query 7
# qend End of alignment in query 8
# sstart Start of alignment in subject 9
# send End of alignment in subject 10
# evalue Expect value 11
# bitscore Bit score 12

MaxError = -1

QueryLabel = ""
TargetLabel = ""
PctId = 0.0
AlignmentLength = 0
Mismatches = 0
GapOpens = 0
GapExtends = 0
QStart = 0
QEnd = 0
TStart = 0
TEnd = 0
Evalue = 0.0
BitScore = 0.0

FileName = "?"
Line = ""

def Die(s):
	print("*** ERROR ***", s, sys.argv, file=sys.stderr)
	sys.exit(1)

def ProgressFile(File, FileSize):
#	if not sys.stderr.isatty():
#	return
	Pos = File.tell()
	Pct = (100.0*Pos)/FileSize
	Str = "%s %5.1f%%\r" % (FileName, Pct)
	sys.stderr.write(Str)

def Progress(i, N):
#	if not sys.stderr.isatty():
	return
	Pct = (100.0*i)/N
	Str = "%5.1f%%\r" % Pct
	sys.stderr.write(Str)

def PrintLine():
	print(Line)

def ParseRec(Line):
	global QueryLabel
	global TargetLabel
	global PctId
	global AlignmentLength
	global Mismatches
	global GapOpens
	global GapExtends
	global QStart
	global QEnd
	global TStart
	global TEnd
	global Evalue
	global BitScore

	Fields = Line.split("\t")
	N = len(Fields)
	if N != 12:
		Die("Expected 12 fields in .b6 record, got %u i :" % (len(Fields), Line))

	QueryLabel = Fields[0]
	TargetLabel = Fields[1]

	if Fields[2] == "*":
		PctId = -1.0
	else:
		PctId = float(Fields[2])

	if Fields[3] == "*":
		AlignmentLength = -1
	else:
		AlignmentLength = int(Fields[3])

	if Fields[4] == "*":
		Mismatches = -1
	else:
		Mismatches = int(Fields[4])

	if Fields[4] == "*":
		GapOpens = -1
	else:
		GapOpens = int(Fields[5])

	QStart = int(Fields[6])
	QEnd = int(Fields[7])
	TStart = int(Fields[8])
	TEnd = int(Fields[9])
	if Fields[10] == "*":
		Evalue = -1.0
		BitScore = -1.0
	else:
		Evalue = float(Fields[10])
		BitScore = float(Fields[11])

def GetRec(File, OnRecord):
	global Line
	while 1:
		Line = File.readline()
		if len(Line) == 0:
			return 0
		if Line[0] == '#':
			continue
		Line = Line.strip()
		if len(Line) == 0:
			return 1
		ParseRec(Line)
		Ok = OnRecord()
		if Ok != None and Ok == 0:
			return 0
		return 1

def ReadFile(argFileName, OnRecord, ShowProgress = True):
	global FileName
	FileName = argFileName
	File = open(FileName)

	if ShowProgress:
		progress.InitFile(File, FileName)
	while GetRec(File, OnRecord):
		if ShowProgress:
			progress.File()
	if ShowProgress:
		progress.FileDone()

def ReadFileOnRec(argFileName, OnRecord, ShowProgress = True):
	ReadFile(argFileName, OnRecord, ShowProgress)

