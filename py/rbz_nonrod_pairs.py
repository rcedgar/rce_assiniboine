"""Conserved-but-not-rod-paired.

A rod duplex is conserved everywhere, so "the pair is conserved" cannot mark a
ribozyme. What should mark one is locally BREAKING the duplex to fold into its
own structure while staying conserved. So fold the window together with its rod
partner, then split the consensus pairs into those that ARE the rod pair
(j ~ C - i) and those that are not, and measure conservation on columns the
duplex has let go of.
"""
import csv, math, os, random, subprocess, statistics, sys
sys.path.insert(0, '/mnt/c/src/rce_assiniboine/py')
import rbz_rod_partner as rp, rbz_rbzness as rz
G = '/mnt/c/src/rce_assiniboine/dez_window_grid'
C = '/mnt/c/src/rce_assiniboine/dez_denovo/min_id60/clusters'
RNA = os.path.expanduser('~/miniconda3/envs/std/bin/RNAalifold')
TMP = '/tmp/claude-1000/s/813319350404/scratchpad'
N_PER = int(sys.argv[1]) if len(sys.argv) > 1 else 300
TOL = 6                       # columns; the partner map is a median over rods

man = {r['model']: r for r in csv.DictReader(open(f'{G}/manifest.tsv'), delimiter='\t')}
single = {r['model']: r for r in csv.DictReader(open(f'{G}/alifold_plus.tsv'), delimiter='\t')}
ends = rp.load_ends(f'{G}/rod_ends.tsv', False)

rng = random.Random(11)          # same seed and sample as the first prototype
tp = [m for m in man if m in single and man[m]['on_target'] == 'yes']
fp = [m for m in man if m in single and man[m]['on_target'] == 'no']
sample = rng.sample(tp, min(N_PER, len(tp))) + rng.sample(fp, min(N_PER, len(fp)))
byc = {}
for m in sample:
    byc.setdefault(man[m]['cluster'], []).append(m)

def pairs_of(ss):
    st, out = [], []
    for i, c in enumerate(ss):
        if c == '(':
            st.append(i)
        elif c == ')' and st:
            out.append((st.pop(), i))
    return out

def conservation(rows):
    """per column: frequency of the most common character, gaps included"""
    out = []
    n = len(rows)
    for k in range(len(rows[0])):
        cnt = {}
        for r in rows:
            cnt[r[k]] = cnt.get(r[k], 0) + 1
        out.append(max(cnt.values()) / n)
    return out

def alifold(rows, tag):
    path = f'{TMP}/{tag}.sto'
    with open(path, 'w') as fh:
        print('# STOCKHOLM 1.0', file=fh)
        for i, r in enumerate(rows):
            print(f's{i:<12} {r}', file=fh)
        print('//', file=fh)
    out = subprocess.run([RNA, '--noPS', path], capture_output=True, text=True)
    os.unlink(path)
    L = out.stdout.strip().split('\n')
    return L[1].split()[0] if len(L) > 1 else None

res = []
for ci, (cn, models) in enumerate(sorted(byc.items()), 1):
    afa = f'{C}/cluster{cn}.afa'
    if not os.path.exists(afa):
        continue
    names, aln = rp.read_fasta(afa)
    if len(aln) > 16:
        aln = aln[::len(aln) // 16][:16]
    pm = rp.partner_map(afa, ends)
    if pm is None:
        continue
    for m in models:
        lo, hi = int(man[m]['col_lo']), int(man[m]['col_hi'])
        pi = rp.interval_partner(pm, lo, hi)
        if pi is None:
            continue
        cols = list(range(lo, hi + 1)) + list(range(pi[0], pi[1] + 1))
        rows = [''.join(r[c] for c in cols) for r in aln]
        ss = alifold(rows, f'n{ci}')
        if ss is None or len(ss) != len(cols):
            continue
        cons = conservation(rows)
        rod_cols = set()
        n_rod = n_non = 0
        for a, b in pairs_of(ss):
            ca, cb = cols[a], cols[b]
            pa, pb = pm[ca], pm[cb]
            is_rod = (pa >= 0 and abs(cb - pa) <= TOL) or \
                     (pb >= 0 and abs(ca - pb) <= TOL)
            if is_rod:
                n_rod += 1
                rod_cols.add(a); rod_cols.add(b)
            else:
                n_non += 1
        free = [k for k in range(len(cols)) if k not in rod_cols]
        cons_free = statistics.fmean([cons[k] for k in free]) if free else 0.0
        n_cons_free = sum(1 for k in free if cons[k] >= 0.9)
        res.append((man[m]['on_target'] == 'yes', m, n_rod, n_non,
                    cons_free, n_cons_free, len(cols)))
    if ci % 25 == 0:
        print(f'  {ci}/{len(byc)} clusters, {len(res)} folded')

print(f'\n{len(res)} windows folded with their rod partner, TOL={TOL} cols')
def rep(lab, key):
    P = [key(r) for r in res if r[0]]
    N = [key(r) for r in res if not r[0]]
    print(f'  {lab:<34} AUC {rz.auc(P, N):.3f}   median TP {statistics.median(P):+.2f}'
          f'  FP {statistics.median(N):+.2f}')
rep('single window n_pairs (baseline)', lambda r: float(single[r[1]]['n_pairs']))
rep('rod pairs in joint fold',          lambda r: r[2])
rep('NON-rod pairs in joint fold',      lambda r: r[3])
rep('frac of pairs that are non-rod',   lambda r: r[3] / max(1, r[2] + r[3]))
rep('conservation of non-rod columns',  lambda r: r[4])
rep('count conserved & not rod-paired', lambda r: r[5])
rep('  same, per column',               lambda r: r[5] / r[6])
