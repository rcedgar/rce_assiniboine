"""Was the +0.014 attenuated by the grid not being rod-aware?

The grid cuts windows on a fixed schedule, so the "partner window" used before
was the nearest grid window, off by a median of 18 columns. Here the partner
interval is folded at its EXACT coordinates, alone -- not jointly with the
window, which is the construction that failed. That is what a rod-aware grid
would supply for the structure feature.
"""
import csv, os, random, statistics, subprocess, sys
sys.path.insert(0, '/mnt/c/src/rce_assiniboine/py')
import rbz_rod_partner as rp, rbz_rbzness as rz
G='/mnt/c/src/rce_assiniboine/dez_window_grid'; C='/mnt/c/src/rce_assiniboine/dez_denovo/min_id60/clusters'
RNA=os.path.expanduser('~/miniconda3/envs/std/bin/RNAalifold'); TMP='/tmp/claude-1000/s/813319350404/scratchpad'
N_PER=int(sys.argv[1]) if len(sys.argv)>1 else 500
man={r['model']:r for r in csv.DictReader(open(f'{G}/manifest.tsv'),delimiter='\t')}
single={r['model']:r for r in csv.DictReader(open(f'{G}/alifold_plus.tsv'),delimiter='\t')}
ends=rp.load_ends(f'{G}/rod_ends.tsv',False)
rng=random.Random(11)
tp=[m for m in man if m in single and man[m]['on_target']=='yes']
fp=[m for m in man if m in single and man[m]['on_target']=='no']
sample=rng.sample(tp,N_PER)+rng.sample(fp,N_PER)
byc={}
for m in sample: byc.setdefault(man[m]['cluster'],[]).append(m)
# index grid windows per cluster for the APPROXIMATE partner
grid={}
for m,r in man.items():
    grid.setdefault(r['cluster'],[]).append((m,int(r['col_lo']),int(r['col_hi'])))

def alifold(rows,tag):
    path=f'{TMP}/{tag}.sto'
    with open(path,'w') as fh:
        print('# STOCKHOLM 1.0',file=fh)
        for i,r in enumerate(rows): print(f's{i:<12} {r}',file=fh)
        print('//',file=fh)
    o=subprocess.run([RNA,'--noPS',path],capture_output=True,text=True); os.unlink(path)
    L=o.stdout.strip().split('\n')
    return L[1].split()[0].count('(') if len(L)>1 else None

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
        cols=list(range(pi[0],min(pi[1]+1,len(aln[0]))))
        if len(cols)<20: continue
        np_exact=alifold([''.join(r[c] for c in cols) for r in aln],f'e{ci}')
        if np_exact is None: continue
        best,bo=None,0
        for mm,a,b in grid.get(cn,()):
            if mm not in single: continue
            o=rp.overlap((a,b),pi)
            if o>bo: best,bo=mm,o
        np_grid=float(single[best]['n_pairs']) if best and bo>=0.5*(pi[1]-pi[0]+1) else None
        res.append((man[m]['on_target']=='yes',float(single[m]['n_pairs']),
                    np_exact,np_grid,hi-lo+1,len(cols)))
    if ci%25==0: print(f'  {ci}/{len(byc)} clusters, {len(res)} done')

use=[r for r in res if r[3] is not None]
print(f'\n{len(res)} windows folded at the EXACT partner interval; {len(use)} also have a grid partner')
print(f'  window width median {statistics.median([r[4] for r in use])}, '
      f'exact partner width median {statistics.median([r[5] for r in use])}')
def rep(lab,key,rows):
    P=[key(r) for r in rows if r[0]]; N=[key(r) for r in rows if not r[0]]
    print(f'  {lab:<40} AUC {rz.auc(P,N):.3f}')
print()
rep('self only (baseline)',          lambda r:r[1], use)
rep('self + 0.5 * GRID partner',     lambda r:r[1]+0.5*r[3], use)
rep('self + 0.5 * EXACT partner',    lambda r:r[1]+0.5*r[2], use)
rep('EXACT partner alone',           lambda r:r[2], use)
rep('GRID  partner alone',           lambda r:r[3], use)
