import sys

fn = "../big_avsum_thumbs/circuclust/avsun_plus_ROD_plant_prec90.circuclust.id90.tsv"

'''
C       VLE_avsunviroid_gb260921:OP918714.1     .       .
H       VLE_avsunviroid_gb260921:OP918715.1     VLE_avsunviroid_gb260921:OP918714.1     +       99.2    399
H       VLE_avsunviroid_gb260921:OP918716.1     VLE_avsunviroid_gb260921:OP918714.1     +       99.0    399
H       VLE_avsunviroid_gb260921:OP918717.1     VLE_avsunviroid_gb260921:OP918714.1     +       99.0    399
'''

centroid2members = {}

for line in open(fn):
	flds = line[:-1].split('\t')
	if flds[0] == 'C':
		centroid2members[flds[1]] = [ flds[1] ]
	elif flds[0] == 'H':
		centroid2members[flds[2]].append(flds[1])
	else:
		assert False

for centroid in list(centroid2members.keys()):
	members = centroid2members[centroid]
	if len(members) == 1:
		continue
	nVLE = 0
	nSRA = 0
	for member in members:
		if member.startswith("VLE_"):
			nVLE += 1
		else:
			nSRA += 1
	print(str(nVLE) + '\t' + str(nSRA) + '\t' + centroid)