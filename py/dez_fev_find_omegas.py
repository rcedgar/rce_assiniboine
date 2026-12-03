#!/usr/bin/python3

import sys
import fev

MIN_EVALUE = 1e-3
MIN_RODNESS = 0.75

FN = sys.argv[1]

RdRPNameSet = set()
RdRPNameSet.add("palms.muscle5")
RdRPNameSet.add("Artverviricota.ABC")
RdRPNameSet.add("Cressdnaviricota.ABC")
RdRPNameSet.add("Duplornaviricota.ABC")
RdRPNameSet.add("Kitrinoviricota.ABC")
RdRPNameSet.add("Kitrinoviricota.CAB")
RdRPNameSet.add("Lenarviricota.ABC")
RdRPNameSet.add("Lenarviricota.CAB")
RdRPNameSet.add("Negarnaviricota.ABC")
RdRPNameSet.add("Negarnaviricota.CAB")
RdRPNameSet.add("Nucleocytoviricota.ABC")
RdRPNameSet.add("Peploviricota.ABC")
RdRPNameSet.add("Pisuviricota.ABC")
RdRPNameSet.add("Pisuviricota.CAB")
RdRPNameSet.add("Uroviricota.ABC")

#         0     1       2 3
# full_hhr3/24-77/6.8e-07/+
def ParseCmHitStr(Str):
	Fields = Str.split('/')
	if len(Fields) != 4:
		sys.stderr.write("Expected 4 fields got " + Str + "\n")
		assert False

	Name = Fields[0]
	FromTo = Fields[1]
	Evalue = float(Fields[2])
	Strand = Fields[3]
	assert Strand == '+' or Strand == '-'

	Fields2 = FromTo.split('-')
	assert len(Fields2) == 2
	From = int(Fields2[0])
	To = int(Fields2[1])

	Lo = min(From, To)
	Hi = max(From, To)

	Tuple = Name, Lo, Hi, Evalue, Strand
	return Tuple

def GetCms():
	cmhits = fev.GetValue("cmhits")
	if cmhits is None:
		return None, None
	Fields = cmhits.split(',')
	assert len(Fields) > 0

	# 3:2:1/full_hhr3/24-77/6.8e-07/+
	FirstField = Fields[0]
	n = FirstField.find('/')
	FirstField = FirstField[:n]
	Fields2 = FirstField.split(':')
	assert len(Fields2) == 3
	N = int(Fields2[0])
	Np = int(Fields2[1])
	Nm = int(Fields2[2])

	assert Fields[0].startswith(FirstField)
	Fields[0] = Fields[0].replace(FirstField, "")[1:]

	CmName_Plus = None
	CmName_Minus = None

	MinEvalue_Plus = 999
	MinEvalue_Minus = 999

	for i in range(0, N):
		Field = Fields[i]
		Name, Lo, Hi, Evalue, Strand = ParseCmHitStr(Field)
		if Evalue > MIN_EVALUE:
			continue
		if Strand == '+':
			if Evalue < MinEvalue_Plus:
				MinEvalue_Plus = Evalue
				CmName_Plus = Name
		elif Strand == '-':
			if Evalue < MinEvalue_Minus:
				MinEvalue_Minus = Evalue
				CmName_Minus = Name
		else:
			assert False

	CmName1 = None
	CmName2 = None
	if CmName_Plus != None and CmName_Minus != None:
		CmName1 = CmName_Plus
		CmName2 = CmName_Minus
	elif CmName_Plus != None:
		CmName1 = CmName_Plus
	elif CmName_Minus != None:
		CmName1 = CmName_Minus

	return CmName1, CmName2

def GetEndlessP():
	return fev.GetValue("endlessp")

def GetEndlessM():
	return fev.GetValue("endlessm")

# maxorfm=195/202(96.5%)
def GetLongOrfs():
	global Len
	HasEndlessP = (GetEndlessP() != None)
	HasEndlessM = (GetEndlessM() != None)
	if HasEndlessP and HasEndlessM:
		return "endless-double-orf"
	elif HasEndlessP or HasEndlessM:
		return "endless-single-orf"

	maxorfp = fev.GetValue("maxorfp")
	maxorfm = fev.GetValue("maxorfm")
	MaxPct = 0
	if maxorfp != None:
		ORFLen = int(maxorfp.split('/')[0])
		Pct = float(ORFLen*100.0)/Len
		MaxPct = max(MaxPct, Pct)
	if maxorfm != None:
		ORFLen = int(maxorfm.split('/')[0])
		Pct = float(ORFLen*100.0)/Len
		MaxPct = max(MaxPct, Pct)
	if MaxPct >= 80:
		return "long-orf"

	return None

def GetRodFold():
	Rodness = fev.GetFloatValue("rodness")
	return Rodness >= MIN_RODNESS

# len=123
# selfhsps=55/18.6
# dust=155/27-68,123-235
# palindrome=50/20.8
# trfpct=22.3
def GetHiRepness():
	global Len

	HiRepness = False
	Sum = 0

	trfpct = fev.GetFloatValue("trfpct")
	if trfpct != None:
		Sum += int(trfpct*Len/100.0)
		if trfpct >= 10.0:
			HiRepness = True

	selfhsps = fev.GetValue("selfhsps")
	if selfhsps != None:
		Fields = selfhsps.split('/')
		n = int(Fields[0])
		if n > Len/10:
			HiRepness = True
		Sum += n

	dust = fev.GetValue("dust")
	if dust != None:
		Fields = dust.split('/')
		n = int(Fields[0])
		if n > Len/10:
			HiRepness = True
		Sum += n

	palindrome = fev.GetValue("palindrome")
	if palindrome != None:
		Fields = palindrome.split('/')
		n = int(Fields[0])
		if n > Len/10:
			HiRepness = True
		Sum += n
	Pct = (Sum*100)/Len
	if Pct > 100.0:
		Pct = 100.0

	if Sum > Len/5:
		HiRepness = True
	return HiRepness

def GetHMMHits():
	HMMNames = []
	HMMEvalues = []
	HMMNameToEvalue = {}

	hmmhits = fev.GetValue("hmmhits")
	if hmmhits != None:
		Fields = hmmhits.split(',')
		for Field in Fields:
			n = Field.find(":orf")
			if n > 0:
				Field = Field[:n]
			Fields2 = Field.split('/')
			assert len(Fields2) == 3
			HMMName = Fields2[0]
			Evalue = float(Fields2[2])

			HMMNames.append(HMMName)
			HMMEvalues.append(Evalue)
			HMMNameToEvalue[HMMName] = Evalue
	return HMMNames, HMMEvalues, HMMNameToEvalue

def GetHMMs():
	dag_evalue = None
	rdrp_evalue = None
	rdrp_name = None

	HMMNames, Evalues, HMMNameToEvalue = GetHMMHits()
	N = len(HMMNames)
	assert len(Evalues) == N
	for i in range(0,N):
		Name = HMMNames[i]
		Evalue = Evalues[i]
		if Name in RdRPNameSet:
			if rdrp_evalue is None or Evalue < rdrp_evalue:
				rdrp_name = Name
				rdrp_evalue = Evalue
		elif Name == "dAg":
			if dag_evalue is None or Evalue < dag_evalue:
				dag_evalue = Evalue

	return dag_evalue, rdrp_evalue, rdrp_name

def IsHH(CmName):
	if CmName is None:
		return False
	s = CmName.lower()
	return (s.find("hh") >= 0)

def IsDV(CmName):
	if CmName is None:
		return False
	s = CmName.lower()
	return (s.find("dv") >= 0)

def AddCmt(s):
	global Comment
	if Comment is None:
		Comment = s
	else:
		Comment += ","
		Comment += s

RecCount = 0
HitCount = 0
def OnRec():
	global Len
	global Comment
	global RecCount
	global HitCount

	RecCount += 1
	if RecCount%1000 == 0:
		sys.stderr.write("%d [%d]\r" % (RecCount, HitCount))

	Label = fev.Label
	if Label.startswith("EMBOSS"):
		return
	Len = fev.GetIntValue("len")
	if Len == 0 or Len is None:
		return

	dag_evalue, rdrp_evalue, rdrp_name = GetHMMs()
	longorfs = GetLongOrfs()
	cmname1, cmname2 = GetCms()
	rodfold = GetRodFold()
	repeats = GetHiRepness()

	Comment = None

	if rodfold:
		AddCmt("rod-fold")
	if dag_evalue != None:
		AddCmt("dAg")

	if cmname1 != None:
		if IsDV(cmname1) and IsDV(cmname2):
			AddCmt("rbz-pair-dv")
			if dag_evalue != None:
				AddCmt("Delta-like")
			else:
				AddCmt("Eta-like")
		elif IsHH(cmname1) and IsHH(cmname2):
			AddCmt("rbz-pair-hh")
			if dag_evalue != None:
				AddCmt("Epsilon-like")
			else:
				AddCmt("Zeta-like")
		elif cmname2 is None:
			AddCmt("unpaired-rbz-" + cmname1)
		elif cmname1 == cmname2:
			AddCmt("novel-rbz-pair-" + cmname1)
		elif cmname1 != cmname2:
			if cmname1 < cmname2:
				AddCmt("novel-rbz-mispair-" + cmname1 + ":" + cmname2)
			else:
				AddCmt("novel-rbz-mispair-" + cmname2 + ":" + cmname1)
		else:
			assert False

	if longorfs != None:
		AddCmt(longorfs)
	if rdrp_evalue != None:
		AddCmt("rdrp")
	if repeats:
		AddCmt("repeats")

	MissingRbz = False
	if cmname1 == None:
		if Len > 500 and rodfold and not repeats and longorfs != None:
			AddCmt("omega")
			HitCount += 1
			MissingRbz = True

	Line = fev.Line
	if Comment != None:
		Line += "\tcomment=%s" % Comment

	Keep = rodfold and cmname1
	if MissingRbz:
		print(Line)

fev.ReadRecsOnRec(FN, OnRec)
