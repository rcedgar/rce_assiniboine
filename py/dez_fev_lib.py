#!/usr/bin/python3

import fev

MIN_RODNESS = 0.7
MIN_LONGORF_PCT = 50
MAX_DAG_EVALUE = 1e-5
MAX_RDRP_EVALUE = 1e-5
RIBOZY_MIN_RODNESS = 0.7
RIBOZY_MAX_REPPCT = 20
RIBOZY_MAX_WILDCARDS = 3
OMEGA_MIN_RODNESS = 0.8
OMEGA_MAX_REPPCT = 10
OMEGA_MIN_LEN = 500
RBZ_LOW_EVALUE = 1e-3
PSI_MAX_EVALUE = 1e-5
HICONF_LOW_EVALUE = 1e-5

CMNameToType = {}
HMMNameToType = {}

def AddCM(Name, Type):
	CMNameToType[Name] = Type

def AddHMM(Name, Type):
	HMMNameToType[Name] = Type

AddHMM("palms.muscle5", "RdRP")
AddHMM("Artverviricota.ABC", "RdRP")
AddHMM("Cressdnaviricota.ABC", "Junk")
AddHMM("Duplornaviricota.ABC", "RdRP")
AddHMM("Kitrinoviricota.ABC", "RdRP")
AddHMM("Kitrinoviricota.CAB", "RdRP")
AddHMM("Lenarviricota.ABC", "RdRP")
AddHMM("Lenarviricota.CAB", "RdRP")
AddHMM("Negarnaviricota.ABC", "RdRP")
AddHMM("Negarnaviricota.CAB", "RdRP")
AddHMM("Nucleocytoviricota.ABC", "RdRP")
AddHMM("Peploviricota.ABC", "RdRP")
AddHMM("Pisuviricota.ABC", "RdRP")
AddHMM("Pisuviricota.CAB", "RdRP")
AddHMM("Uroviricota.ABC", "RdRP")

AddHMM("dAg", "dAg")

AddCM("DVR4", "dv")
AddCM("hairpin-meta", "hp")
AddCM("Hammerhead_II", "hh")
AddCM("hhr_all_270322", "hh")
AddCM("new_hhr7", "hh")
AddCM("twister-P1", "twister")
AddCM("new_vs5", "vs")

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

CMNames = []
CMTypes = []
CMEvalues = []
CMLos = []
CMHis = []
CMStrands = []

def SetCMs():
	global CMNames
	global CMTypes
	global CMEvalues
	global CMLos
	global CMHis
	global CMStrands

	CMNames = []
	CMTypes = []
	CMEvalues = []
	CMLos = []
	CMHis = []
	CMStrands = []

	cmhits = fev.GetValue("cmhits")
	if cmhits is None:
		return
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

	for i in range(0, N):
		Field = Fields[i]
		Name, Lo, Hi, Evalue, Strand = ParseCmHitStr(Field)
		Type = CMNameToType[Name]

		CMNames.append(Name)
		CMTypes.append(Type)
		CMEvalues.append(Evalue)
		CMLos.append(Lo)
		CMHis.append(Hi)
		CMStrands.append(Strand)

LongOrf = ""

# maxorf=86/11.1
# maxorf=endless-single
def SetLongOrf():
	global Len
	global LongOrf

	LongOrf = ""
	maxorf = fev.GetValue("maxorf")
	if maxorf == None:
		return

	if maxorf.startswith("endless"):
		LongOrf = maxorf.split('/')[0]
		return

	ORFLen = int(maxorf.split('/')[0])
	Pct = float(ORFLen*100.0)/Len
	if Pct >= MIN_LONGORF_PCT:
		LongOrf = "long-orf"

def GetLongOrf():
	return LongOrf

Rodness = 0.0
def SetRodness():
	global Rodness
	Rodness = fev.GetFloatValue("rodness")
	if Rodness == None:
		Rodness = 0.0

def GetRodness():
	return Rodness

Wildcards = 0
def SetWildcards():
	global Wildcards
	Wildcards = fev.GetIntValue("wildcards")
	if Wildcards is None:
		Wildcards = 0

def GetCircleDist12(L, i, j):
	assert i < j
	d1 = j - i
	assert d1 >= 0 and d1 < L

	d2 = L + i - j
	assert d2 >= 0 and d2 < L

	return min(d1, d2)

def GetCircleDist(L, i, j):
	if i < j:
		return GetCircleDist12(L, i, j)
	elif i > j:
		return GetCircleDist12(L, j, i)
	else:
		return 0

RepPct = None

# len=123
# selfhsps=397/39.2/99.0
# dust=155/27-68,123-235
# trfpct=22.3
def SetRepPct():
	global Len
	global RepPct

	Sum = 0

	trfpct = fev.GetFloatValue("trfpct")
	if trfpct != None:
		Sum += int(trfpct*Len/100.0)

	selfhsps = fev.GetValue("selfhsps")
	if selfhsps != None:
		Fields = selfhsps.split('/')
		n = int(Fields[0])
		Sum += n

	dust = fev.GetValue("dust")
	if dust != None:
		Fields = dust.split('/')
		n = int(Fields[0])
		Sum += n

	RepPct = (100.0*Sum)/Len
	if RepPct > 100:
		RepPct = 100

HMMNames = []
HMMTypes = []
HMMEvalues = []

def SetHMMs():
	global HMMNames
	global HMMTypes
	global HMMEvalues

	HMMNames = []
	HMMEvalues = []
	HMMTypes = []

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
			Type = HMMNameToType[HMMName]

			HMMNames.append(HMMName)
			HMMTypes.append(Type)
			HMMEvalues.append(Evalue)

Len = None
def SetLen():
	global Len
	Len = fev.GetIntValue("len")

Comment = None

def ClearCmt():
	global Comment
	Comment = None

def AddCmt(s):
	global Comment
	if s is None or s == "":
		return
	if Comment is None:
		Comment = s
	else:
		Comment += ","
		Comment += s

def PrintMe(f):
	f.write("\n")
	f.write("Label=%s\n" % str(fev.Label))

	N = len(HMMNames)
	for i in range(0, N):
		f.write("HMM[%d] name=%s type=%s E=%.3g\n" % (i, HMMNames[i], HMMTypes[i], HMMEvalues[i]))

	N = len(CMNames)
	for i in range(0, N):
		f.write("CM[%d] name=%s type=%s E=%.3g strand=%s\n" % (i, CMNames[i], CMTypes[i], CMEvalues[i], CMStrands[i]))

def GetRbzPair():
	BestPlusType = None
	BestMinusType = None
	BestPlusEvalue = 999
	BestMinusEvalue = 999

	N = len(CMNames)
	for i in range(0, N):
		Strand = CMStrands[i]
		Type = CMTypes[i]
		Evalue = CMEvalues[i]
		if Strand == "+":
			if Evalue < BestPlusEvalue:
				BestPlusType = Type
				BestPlusEvalue = Evalue
		elif Strand == "-":
			if Evalue < BestMinusEvalue:
				BestMinusType = Type
				BestMinusEvalue = Evalue
		else:
			assert False
	if BestPlusEvalue <= BestMinusEvalue:
		return BestPlusType, BestPlusEvalue, BestMinusType, BestMinusEvalue
	else:
		return BestMinusType, BestMinusEvalue, BestPlusType, BestPlusEvalue

def GetTopRbz():
	BestType = None
	BestEvalue = 999

	N = len(CMNames)
	for i in range(0, N):
		Strand = CMStrands[i]
		Type = CMTypes[i]
		Evalue = CMEvalues[i]
		if Evalue < BestEvalue:
			BestType = Type
			BestEvalue = Evalue
	return BestType, BestEvalue

def HasDag():
	N = len(HMMNames)
	for i in range(0, N):
		if HMMTypes[i] == "dAg" and HMMEvalues[i] <= MAX_DAG_EVALUE:
			return True
	return False

def HasRdRP():
	N = len(HMMNames)
	for i in range(0, N):
		if HMMTypes[i] == "RdRP" and HMMEvalues[i] <= MAX_RDRP_EVALUE:
			return True
	return False

def GetHiconfCat():
	if RepPct > 50:
		return "repeats"
	if Wildcards > RIBOZY_MAX_WILDCARDS:
		return None

	if Rodness >= RIBOZY_MIN_RODNESS and RepPct <= RIBOZY_MAX_REPPCT:
		BestPlusType, BestPlusEvalue, BestMinusType, BestMinusEvalue = GetRbzPair()
		MinEvalue = min(BestPlusEvalue, BestMinusEvalue)
		if BestPlusType != None and BestMinusType != None:
			if MinEvalue > HICONF_LOW_EVALUE:
				return None
			if BestPlusType == BestMinusType:
				if BestPlusType == "dv":
					if HasDag():
						return "ribozy-delta"
					else:
						return "ribozy-eta"
				elif BestPlusType == "hh":
					if HasDag():
						return "ribozy-epsilon"
					else:
						return "ribozy-zeta"
				else:
					if HasDag():
						return "ribozy-paired-dAg-" + BestPlusType
					else:
						return "ribozy-paired-" + BestPlusType
			else:
				if BestPlusType < BestMinusType:
					return "ribozy-mismatched-" + BestPlusType + "-" + BestMinusType
				else:
					return "ribozy-mismatched-" + BestMinusType + "-" + BestPlusType
		else:
			BestType, BestEvalue = GetTopRbz()
			if BestType == None:
				if Len >= OMEGA_MIN_LEN and Rodness >= OMEGA_MIN_RODNESS and RepPct <= OMEGA_MAX_REPPCT and LongOrf.startswith("endless-double"):
					return "omega"
			elif BestEvalue <= PSI_MAX_EVALUE:
				if Len >= OMEGA_MIN_LEN and Rodness >= OMEGA_MIN_RODNESS and RepPct <= OMEGA_MAX_REPPCT and LongOrf.startswith("endless-double"):
					return "psi-" + BestType

	return None

def GetRbzComments():
	BestPlusType, BestPlusEvalue, BestMinusType, BestMinusEvalue = GetRbzPair()
	if BestPlusType != None and BestMinusType != None:
		if BestPlusType == BestMinusType:
			return "rbz-paired-" + BestPlusType
		else:
			if BestPlusType < BestMinusType:
				return "rbz-mismatched-" + BestPlusType + "-" + BestMinusType
			else:
				return "rbz-mismatched-" + BestMinusType + "-" + BestPlusType
	else:
		BestType, BestEvalue = GetTopRbz()
		if BestType is None:
			return None
		if BestEvalue <= RBZ_LOW_EVALUE:
			return "rbz-unpaired-" + BestType
		else:
			return "rbz-high-evalue-unpaired-" + BestType

def ParseLine(Line):
	Found = fev.ParseLine(Line)
	if not Found:
		return

	SetLen()
	SetCMs()
	SetHMMs()
	SetLongOrf()
	SetRepPct()
	SetRodness()
	SetWildcards()

def SetCmt():
	global Comment

	ClearCmt()

	CRbz = GetRbzComments()
	AddCmt(CRbz)

	if HasDag():
		AddCmt("dAg")
	if HasRdRP():
		AddCmt("RdRP")

	LongOrf = GetLongOrf()
	if LongOrf != None:
		AddCmt(LongOrf)

	Rodness = GetRodness()
	if Rodness > MIN_RODNESS:
		AddCmt("rod-fold")

	HiCat = GetHiconfCat()
	if HiCat != None:
		AddCmt("hiconf:" + HiCat)

	if Comment is None or Comment == "":
		Comment = "no-interesting-features"

	fev.SetField("comment", Comment)
