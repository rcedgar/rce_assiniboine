#!/usr/bin/python3

# Score circular RNA secondary structures for viroid-like "unrollability":
# an elongated axis which may carry side stems, as opposed to a perfect
# inverted-repeat rod at one extreme or a spiky multi-armed structure at
# the other.
#
# Input is TSV with a label and a dot-bracket string.
# Output is TSV: label repeatness elongation decoration monotonicity rollness
#
#   repeatness    Fraction of circular windows of length W (default 8) in which
#                 every position is paired. 1 when the structure is a perfect
#                 inverted repeat; near 0 for a plausible RNA structure where
#                 loops and bulges interrupt the helices at least every W nt.
#
#   elongation    Backbone length in base pairs / (L/2), capped at 1.
#                 The backbone is the longest unbranched chain of base pairs
#                 through the loop tree (its weighted diameter). A rod is ~1;
#                 a star of short stems is near 0.
#
#   decoration    Fraction of base pairs which are NOT on the backbone, i.e.
#                 the side-stem load. A perfect rod is 0; viroids are clearly
#                 nonzero; a structure with several comparable arms is high.
#
#   monotonicity  2 / (number of direction reversals of the axis coordinate
#                 x(i) walked around the circle), capped at 1. For a structure
#                 which unrolls cleanly x(i) is a tent, out along the axis once
#                 and back once, so there are exactly 2 reversals. Each side
#                 excursion adds 2 more. This counts how many times the chain
#                 leaves the axis, whereas decoration measures how much of the
#                 pairing sits off the axis; a few large side stems and many
#                 tiny ones are distinguished by these two differently.
#
#                 Note: the total variation of x(i) cannot be used here. Every
#                 base pair is crossed exactly twice in a circular traversal,
#                 so the total variation is fixed at 2*(pairs traversed) and
#                 collapses to a pair count, carrying no shape information.
#                 The reversal count is not determined by the pair counts.
#
#   rollness      elongation * (1 - decoration).
#
# Note on calibration: the elongation normalizer (L/2) and the combined
# rollness formula are NOT calibrated against real data. The component
# columns are reported separately so the distribution over known
# viroids/obelisks can be inspected before committing to a formula.
#
# monotonicity is deliberately NOT a factor in rollness. It falls with the
# NUMBER of side excursions irrespective of their size, and a viroid-like rod
# carrying several small side stems therefore scores below a three-armed star,
# which is the wrong order. It is reported as a diagnostic only: read it as
# "how many times the chain leaves the axis", alongside decoration's "how much
# pairing is off the axis".
#
# Dot-bracket is read in linear order with a stack, which is what RNAfold -c
# emits for circular sequences (no pair is written as crossing the origin).
# Circularity enters through the window wrap in repeatness, the wrap in the
# total variation, and the treatment of the exterior loop as an ordinary node
# of the loop tree.

import sys
import argparse

AP = argparse.ArgumentParser(
  description = "Score circular RNA dot-bracket structures for viroid-like rod character.")
AP.add_argument("files", nargs = '*', metavar = "FILE",
  help = "Input TSV file(s), default stdin")
AP.add_argument("--columns", metavar = "N,M", default = "1,2",
  help = "1-based label and dot-bracket column numbers (default 1,2)")
AP.add_argument("--window", metavar = "W", type = int, default = 8,
  help = "Window length for repeatness (default 8)")
Args = AP.parse_args()

Fields = Args.columns.split(',')
if len(Fields) != 2:
	AP.error("--columns needs N,M")
try:
	LabelCol = int(Fields[0])
	DBCol = int(Fields[1])
except ValueError:
	AP.error("--columns needs N,M as integers")
if LabelCol < 1 or DBCol < 1:
	AP.error("--columns numbers are 1-based")

W = Args.window
if W < 1:
	AP.error("--window must be >= 1")

FileNames = Args.files

OPEN = "([{<"
CLOSE = ")]}>"

def GetPairs(DB):
	# Returns ItoJ, or None if the dot-bracket is malformed.
	L = len(DB)
	ItoJ = [ None ]*L
	Stacks = {}
	for c in OPEN:
		Stacks[c] = []
	for i in range(L):
		c = DB[i]
		k = OPEN.find(c)
		if k >= 0:
			Stacks[OPEN[k]].append(i)
			continue
		k = CLOSE.find(c)
		if k >= 0:
			Stack = Stacks[OPEN[k]]
			if len(Stack) == 0:
				return None
			j = Stack.pop()
			ItoJ[i] = j
			ItoJ[j] = i
			continue
		if c != '.' and c != ':' and c != ',' and c != '_' and c != '-':
			return None
	for c in OPEN:
		if len(Stacks[c]) > 0:
			return None
	return ItoJ

def GetRepeatness(ItoJ, W):
	# Fraction of the L circular windows of length W with no unpaired position.
	L = len(ItoJ)
	if L == 0:
		return 0.0
	if W > L:
		W = L
	# Number of unpaired positions in the window starting at i, computed
	# incrementally around the circle.
	n = 0
	for k in range(W):
		if ItoJ[k] is None:
			n += 1
	Good = 0
	for i in range(L):
		if n == 0:
			Good += 1
		if ItoJ[i] is None:
			n -= 1
		if ItoJ[(i + W)%L] is None:
			n += 1
	return Good/L

def GetLoopTree(ItoJ):
	# Nodes are loops, edges are base pairs. Node 0 is the exterior loop,
	# which for a circular sequence is an ordinary loop. Returns:
	#   Adj           Adj[Node] = list of neighbour nodes
	#   NodeOfPos     loop node containing each unpaired position
	#   PairNodes     list of (ParentNode, ChildNode) per base pair
	#   PairOfPos     PairOfPos[i] = index into PairNodes, or None
	L = len(ItoJ)
	Adj = [ [] ]
	NodeOfPos = [ None ]*L
	PairOfPos = [ None ]*L
	PairNodes = []
	Stack = [ 0 ]
	for i in range(L):
		j = ItoJ[i]
		if j is None:
			NodeOfPos[i] = Stack[-1]
			continue
		if j > i:
			Parent = Stack[-1]
			Child = len(Adj)
			Adj.append([])
			Adj[Parent].append(Child)
			Adj[Child].append(Parent)
			PairOfPos[i] = len(PairNodes)
			PairOfPos[j] = len(PairNodes)
			PairNodes.append((Parent, Child))
			Stack.append(Child)
		else:
			Stack.pop()
	assert len(Stack) == 1
	return Adj, NodeOfPos, PairNodes, PairOfPos

def GetFarthest(Adj, Start):
	# Breadth-first search by edge count. The loop tree is a tree, so the
	# farthest node and the parent pointers give a longest path from Start.
	N = len(Adj)
	Dist = [ -1 ]*N
	Parent = [ -1 ]*N
	Dist[Start] = 0
	Queue = [ Start ]
	qi = 0
	Best = Start
	while qi < len(Queue):
		Node = Queue[qi]
		qi += 1
		if Dist[Node] > Dist[Best]:
			Best = Node
		for Node2 in Adj[Node]:
			if Dist[Node2] < 0:
				Dist[Node2] = Dist[Node] + 1
				Parent[Node2] = Node
				Queue.append(Node2)
	return Best, Parent

def GetBackbone(Adj):
	# Weighted diameter of the loop tree, as a list of nodes. Each edge is one
	# base pair, so the number of edges is the backbone length in pairs.
	End1, _ = GetFarthest(Adj, 0)
	End2, Parent = GetFarthest(Adj, End1)
	Path = []
	Node = End2
	while Node != -1:
		Path.append(Node)
		Node = Parent[Node]
	return Path

def GetAxis(Adj, Path):
	# Axis coordinate per loop node. Backbone nodes are numbered 0..K along the
	# path. A node in a side branch gets its attachment point's coordinate plus
	# its depth into the branch, so that entering and leaving the branch shows
	# up as an excursion in the profile. Projecting branch depth onto the axis
	# is not geometrically meaningful; it is a measure of how much traversal
	# happens before the chain returns to the axis.
	N = len(Adj)
	X = [ None ]*N
	Queue = []
	for k in range(len(Path)):
		X[Path[k]] = float(k)
		Queue.append(Path[k])
	qi = 0
	while qi < len(Queue):
		Node = Queue[qi]
		qi += 1
		for Node2 in Adj[Node]:
			if X[Node2] is None:
				X[Node2] = X[Node] + 1
				Queue.append(Node2)
	return X

def GetReversals(Xs):
	# Number of direction reversals of a circular profile. Runs of equal
	# values are collapsed first, so flat stretches such as loops do not
	# count as reversals.
	L = len(Xs)
	Signs = []
	for i in range(L):
		d = Xs[(i + 1)%L] - Xs[i]
		if d > 0:
			Signs.append(1)
		elif d < 0:
			Signs.append(-1)
	n = len(Signs)
	if n == 0:
		return 0
	Reversals = 0
	for i in range(n):
		if Signs[i] != Signs[(i + 1)%n]:
			Reversals += 1
	return Reversals

def GetScores(DB):
	L = len(DB)
	ItoJ = GetPairs(DB)
	if ItoJ is None:
		return None

	Repeatness = GetRepeatness(ItoJ, W)

	Adj, NodeOfPos, PairNodes, PairOfPos = GetLoopTree(ItoJ)
	NPairs = len(PairNodes)
	if NPairs == 0 or L == 0:
		return Repeatness, 0.0, 0.0, 0.0, 0.0

	Path = GetBackbone(Adj)
	K = len(Path) - 1
	BackboneNodes = set(Path)
	if K == 0:
		return Repeatness, 0.0, 1.0, 0.0, 0.0

	X = GetAxis(Adj, Path)

	Elongation = K/(L/2)
	if Elongation > 1:
		Elongation = 1.0

	# Pairs on the backbone are the edges between consecutive path nodes.
	NBackbonePairs = 0
	for Parent, Child in PairNodes:
		if Parent in BackboneNodes and Child in BackboneNodes:
			NBackbonePairs += 1
	Decoration = (NPairs - NBackbonePairs)/NPairs

	# Axis coordinate per nucleotide. A paired position sits on the boundary
	# between the two loops its pair joins, so it takes the midpoint; this
	# makes a helix a run of half-integer steps along the axis.
	Xs = L*[ 0.0 ]
	for i in range(L):
		p = PairOfPos[i]
		if p is None:
			Xs[i] = X[NodeOfPos[i]]
		else:
			Parent, Child = PairNodes[p]
			Xs[i] = (X[Parent] + X[Child])/2

	Reversals = GetReversals(Xs)
	if Reversals < 2:
		Monotonicity = 1.0
	else:
		Monotonicity = 2/Reversals

	Rollness = Elongation*(1 - Decoration)
	return Repeatness, Elongation, Decoration, Monotonicity, Rollness

def DoFile(f, FileName):
	LineNr = 0
	for Line in f:
		LineNr += 1
		Line = Line.rstrip('\n').rstrip('\r')
		if len(Line) == 0:
			continue
		Fields = Line.split('\t')
		if len(Fields) < LabelCol or len(Fields) < DBCol:
			sys.stderr.write("%s line %d: too few fields\n" % (FileName, LineNr))
			continue
		Label = Fields[LabelCol-1].strip()
		DB = Fields[DBCol-1].strip()
		Scores = GetScores(DB)
		if Scores is None:
			sys.stderr.write("%s line %d: bad dot-bracket for '%s'\n" % (FileName, LineNr, Label))
			continue
		Repeatness, Elongation, Decoration, Monotonicity, Rollness = Scores
		print("%s\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f" % \
		  (Label, Repeatness, Elongation, Decoration, Monotonicity, Rollness))

print("label\trepeatness\telongation\tdecoration\tmonotonicity\trollness")
if len(FileNames) == 0:
	DoFile(sys.stdin, "(stdin)")
else:
	for FileName in FileNames:
		f = open(FileName)
		DoFile(f, FileName)
		f.close()
