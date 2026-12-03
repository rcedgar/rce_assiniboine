import sys

ucfn = "../dv/dv.minlen1200.uclust_pctid90.uc"

cluster2members = {}

for line in open(ucfn):
    flds = line[:-1].split('\t')
    q = flds[8]
    t = flds[9]
    X = flds[0]
    if X == 'S':
        cluster2members[q] = [ q ]
    elif X == 'H':
        cluster2members[t].append(q)

def is_refseq(label):
    return label.startswith("NC_")

def is_complete(label):
    return label.find("complete") > 0

def better(label1, label2):
    if is_refseq(label1):
        return label1
    if is_refseq(label2):
        return label2
    if is_complete(label1):
        return label1
    if is_complete(label2):
        return label2
    return label1

for centroid in list(cluster2members.keys()):
    members = cluster2members[centroid]
    rep = members[0]
    for member in members[1:]:
        if better(member, rep):
            rep = member
    print(rep)