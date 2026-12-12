#!/usr/bin/env python3
"""Locate a circle's rod ends from its fold, by the equator heuristic.

If a circle folds as a rod with register i + j = C, then every rod pair has the
same midpoint C/2, and the two rod ends are at C/2 and C/2 + L/2: the midpoint is
ambiguous by half a circumference on a circle, and both branches are ends. The
pair of largest circular separation sits at the equator, farthest from both ends,
and gives the most reliable estimate of C.

The spread of midpoints over all pairs measures how rod-like the circle is: for a
clean rod it is near zero, and a circle with several independent domains has no
single register.

Writes rod_ends.tsv: acc, length, end1, end2, equator separation, and the
circular sd of the midpoint over all pairs, in units of L.
"""
import math, os, sys

def pair_table(ss):
    p=[-1]*len(ss); st=[]
    for i,c in enumerate(ss):
        if c=='(': st.append(i)
        elif c==')' and st:
            j=st.pop(); p[i]=j; p[j]=i
    return p

def read_fold(path):
    out={}; name=seq=None
    for line in open(path):
        line=line.rstrip('\n')
        if line.startswith('>'): name=line[1:].split()[0]; seq=None
        elif name and seq is None and line and line[0] in 'ACGUTN': seq=line.strip()
        elif name and seq is not None and line and line[0] in '.()':
            out[name]=(seq, ''.join(c for c in line if c in '.()')[:len(seq)])
            name=None
    return out

print('acc','length','end1','end2','equator_sep','midpoint_sd',sep='\t')
for fn in sys.argv[1:]:
    for acc,(seq,ss) in read_fold(fn).items():
        L=len(ss); pt=pair_table(ss)
        pairs=[(i,pt[i]) for i in range(L) if pt[i]>i]
        if not pairs: continue
        # circular separation, at most L/2
        def sep(i,j):
            d=abs(i-j)
            return min(d,L-d)
        # the equator: the pair of largest circular separation
        i,j=max(pairs,key=lambda t:sep(*t))
        # midpoint of the arc that does NOT wrap, then both branches
        if abs(i-j)<=L/2: m=((i+j)//2)%L
        else: m=((i+j+L)//2)%L
        e1,e2=m,(m+L//2)%L
        # circular sd of the midpoint over all pairs, as a rod-ness measure.
        # midpoints live on a circle of circumference L/2, so double the angle.
        ang=[]
        for a,b in pairs:
            if abs(a-b)<=L/2: mm=((a+b)/2.0)%L
            else: mm=((a+b+L)/2.0)%L
            ang.append(4*math.pi*mm/L)
        C=sum(math.cos(t) for t in ang)/len(ang)
        S=sum(math.sin(t) for t in ang)/len(ang)
        R=math.hypot(C,S)
        sd=(math.sqrt(-2*math.log(R))/(4*math.pi)) if 0<R<1 else 0.0
        print(acc,L,e1,e2,sep(i,j),f'{sd:.4f}',sep='\t')
