"""Prototype: fold a window TOGETHER WITH its rod partner, and ask whether the
consensus structure over the pair separates ribozyme windows better than the
same window folded alone."""
import csv, glob, os, random, subprocess, statistics, sys, tempfile
sys.path.insert(0, '/mnt/c/src/rce_assiniboine/py')
import rbz_rod_partner as rp, rbz_rbzness as rz
G = '/mnt/c/src/rce_assiniboine/dez_window_grid'
C = '/mnt/c/src/rce_assiniboine/dez_denovo/min_id60/clusters'
RNA = os.path.expanduser('~/miniconda3/envs/std/bin/RNAalifold')
TMP = '/tmp/claude-1000/s/813319350404/scratchpad'
N_PER = int(sys.argv[1]) if len(sys.argv) > 1 else 300

man = {r['model']: r for r in csv.DictReader(open(f'{G}/manifest.tsv'), delimiter='\t')}
single = {r['model']: r for r in csv.DictReader(open(f'{G}/alifold_plus.tsv'), delimiter='\t')}
ends = rp.load_ends(f'{G}/rod_ends.tsv', False)

rng = random.Random(11)
tp = [m for m in man if m in single and man[m]['on_target'] == 'yes']
fp = [m for m in man if m in single and man[m]['on_target'] == 'no']
sample = rng.sample(tp, min(N_PER, len(tp))) + rng.sample(fp, min(N_PER, len(fp)))
byc = {}
for m in sample:
    byc.setdefault(man[m]['cluster'], []).append(m)
print(f'{len(sample)} windows over {len(byc)} clusters')

def alifold(aln, cols, tag):
    rows = [''.join(r[c] for c in cols) for r in aln]
    path = f'{TMP}/{tag}.sto'
    with open(path, 'w') as fh:
        print('# STOCKHOLM 1.0', file=fh)
        for i, r in enumerate(rows):
            print(f's{i:<12} {r}', file=fh)
        print('//', file=fh)
    out = subprocess.run([RNA, '--noPS', path], capture_output=True, text=True)
    os.unlink(path)
    L = out.stdout.strip().split('\n')
    if len(L) < 2:
        return None
    ss = L[1].split()[0]
    try:
        inner = L[1][L[1].index('(', len(ss)) + 1:L[1].rindex(')')]
        tot, rest = inner.split('=')
        en, cov = rest.split('+')
        return ss.count('('), float(tot), float(en), float(cov)
    except Exception:
        return ss.count('('), 0.0, 0.0, 0.0

res = []
for ci, (cn, models) in enumerate(sorted(byc.items()), 1):
    afa = f'{C}/cluster{cn}.afa'
    if not os.path.exists(afa):
        continue
    names, aln = rp.read_fasta(afa)
    if len(aln) > 16:
        step = len(aln) // 16
        aln = aln[::step][:16]
    pm = rp.partner_map(afa, ends)
    if pm is None:
        continue
    for m in models:
        lo, hi = int(man[m]['col_lo']), int(man[m]['col_hi'])
        pi = rp.interval_partner(pm, lo, hi)
        if pi is None:
            continue
        cols = list(range(lo, hi + 1)) + list(range(pi[0], pi[1] + 1))
        r = alifold(aln, cols, f'p{ci}')
        if r is None:
            continue
        res.append((man[m]['on_target'] == 'yes', m, r))
    if ci % 20 == 0:
        print(f'  {ci}/{len(byc)} clusters, {len(res)} folded')

print(f'\n{len(res)} windows folded with their rod partner')
def auc_of(key):
    P = [key(t, m, r) for t, m, r in res if t]
    N = [key(t, m, r) for t, m, r in res if not t]
    return rz.auc(P, N), statistics.median(P), statistics.median(N)
for lab, key in (
    ('single window  n_pairs ', lambda t, m, r: float(single[m]['n_pairs'])),
    ('single window  covar   ', lambda t, m, r: -float(single[m]['covar'])),
    ('PAIRED window  n_pairs ', lambda t, m, r: r[0]),
    ('PAIRED window  covar   ', lambda t, m, r: -r[3]),
    ('PAIRED minus single    ', lambda t, m, r: r[0] - float(single[m]['n_pairs'])),
):
    a, mp, mn = auc_of(key)
    print(f'  {lab} AUC {a:.3f}   median TP {mp:+.2f}  FP {mn:+.2f}')
