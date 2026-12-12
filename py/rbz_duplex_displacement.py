"""Does adding the partner destroy the window's own local structure?

If so it explains both negatives: the single-window fold works BECAUSE it
excludes the partner, which forces local structure to reveal itself. Put the
partner back and the long duplex wins the energetic competition and hides the
ribozyme.
"""
import csv, os, random, subprocess, statistics, sys
sys.path.insert(0, '/mnt/c/src/rce_assiniboine/py')
import rbz_rod_partner as rp, rbz_rbzness as rz
G='/mnt/c/src/rce_assiniboine/dez_window_grid'; C='/mnt/c/src/rce_assiniboine/dez_denovo/min_id60/clusters'
RNA=os.path.expanduser('~/miniconda3/envs/std/bin/RNAalifold'); TMP='/tmp/claude-1000/s/813319350404/scratchpad'
man={r['model']:r for r in csv.DictReader(open(f'{G}/manifest.tsv'),delimiter='\t')}
single={r['model']:r for r in csv.DictReader(open(f'{G}/alifold_plus.tsv'),delimiter='\t')}
ends=rp.load_ends(f'{G}/rod_ends.tsv',False)
rng=random.Random(11)
tp=[m for m in man if m in single and man[m]['on_target']=='yes']
fp=[m for m in man if m in single and man[m]['on_target']=='no']
sample=rng.sample(tp,300)+rng.sample(fp,300)
byc={}
for m in sample: byc.setdefault(man[m]['cluster'],[]).append(m)
def pairs_of(ss):
    st,out=[],[]
    for i,c in enumerate(ss):
        if c=='(': st.append(i)
        elif c==')' and st: out.append((st.pop(),i))
    return out
def alifold(rows,tag):
    p=f'{TMP}/{tag}.sto'
    with open(p,'w') as fh:
        print('# STOCKHOLM 1.0',file=fh)
        for i,r in enumerate(rows): print(f's{i:<12} {r}',file=fh)
        print('//',file=fh)
    o=subprocess.run([RNA,'--noPS',p],capture_output=True,text=True); os.unlink(p)
    L=o.stdout.strip().split('\n')
    return L[1].split()[0] if len(L)>1 else None
res=[]
for ci,(cn,models) in enumerate(sorted(byc.items()),1):
    afa=f'{C}/cluster{cn}.afa'
    if not os.path.exists(afa): continue
    names,aln=rp.read_fasta(afa)
    if len(aln)>16: aln=aln[::len(aln)//16][:16]
    pm=rp.partner_map(afa,ends)
    if pm is None: continue
    for m in models:
        lo,hi=int(man[m]['col_lo']),int(man[m]['col_hi'])
        pi=rp.interval_partner(pm,lo,hi)
        if pi is None: continue
        w=list(range(lo,hi+1)); jc=w+list(range(pi[0],pi[1]+1))
        rows=[''.join(r[c] for c in jc) for r in aln]
        ss=alifold(rows,f'm{ci}')
        if ss is None or len(ss)!=len(jc): continue
        nw=len(w)
        intra=sum(1 for a,b in pairs_of(ss) if a<nw and b<nw)
        res.append((man[m]['on_target']=='yes',float(single[m]['n_pairs']),intra))
print(f'\n{len(res)} windows')
for lab,sel in (('TP windows',[r for r in res if r[0]]),('FP windows',[r for r in res if not r[0]])):
    a=statistics.median([r[1] for r in sel]); b=statistics.median([r[2] for r in sel])
    kept=statistics.median([r[2]/r[1] for r in sel if r[1]>0])
    print(f'  {lab}: pairs folded ALONE {a:.0f}  -> still intra-window WITH partner {b:.0f}'
          f'   (median kept {kept:.0%})')
print(f"\n  AUC of intra-window pairs in the joint fold "
      f"{rz.auc([r[2] for r in res if r[0]],[r[2] for r in res if not r[0]]):.3f}")
