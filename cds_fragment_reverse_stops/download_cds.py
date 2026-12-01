#!/usr/bin/env python3
"""
Download randomly selected bacterial protein-coding nt sequences from GenBank.

1. esearch nuccore for single-gene bacterial records:
     bacteria[orgn] AND "complete cds"[title] AND 300:5000[slen]
2. Randomly sample record IDs (seeded).
3. efetch rettype=fasta_cds_na in batches; keep one random valid CDS per record
   (length %3 == 0, ends in stop, no internal stop, no non-ACGT, not partial).
4. Stop when N CDSs collected.

Usage: download_cds.py N out.fa [seed]
"""
import random, sys, time, re, urllib.request, urllib.parse

E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
TOOL = "cds_fragment_experiment"
TERM = 'bacteria[orgn] AND "complete cds"[title] AND 300:5000[slen]'
STOPS = {"TAA", "TAG", "TGA"}

def eutil(name, params):
	params = dict(params, tool=TOOL)
	data = urllib.parse.urlencode(params).encode()
	for attempt in range(6):
		try:
			with urllib.request.urlopen(E + name, data=data, timeout=120) as r:
				return r.read().decode()
		except Exception as e:
			sys.stderr.write("retry %s: %s\n" % (name, e))
			time.sleep(3 * (attempt + 1))
	raise RuntimeError("eutils failed")

def all_ids():
	x = eutil("esearch.fcgi", dict(db="nuccore", term=TERM, retmax=0, usehistory="y"))
	count = int(re.search(r"<Count>(\d+)</Count>", x).group(1))
	webenv = re.search(r"<WebEnv>(\S+?)</WebEnv>", x).group(1)
	qk = re.search(r"<QueryKey>(\d+)</QueryKey>", x).group(1)
	ids = []
	step = 10000
	for start in range(0, count, step):
		x = eutil("esearch.fcgi", dict(db="nuccore", WebEnv=webenv, query_key=qk,
		                               retstart=start, retmax=step))
		ids += re.findall(r"<Id>(\d+)</Id>", x)
		time.sleep(0.4)
	sys.stderr.write("%d records matched, %d ids retrieved\n" % (count, len(ids)))
	return ids

def parse_fasta(text):
	label, seq = None, []
	for line in text.splitlines():
		if line.startswith(">"):
			if label is not None:
				yield label, "".join(seq)
			label, seq = line[1:], []
		elif line.strip():
			seq.append(line.strip())
	if label is not None:
		yield label, "".join(seq)

def valid_cds(label, s):
	if "partial=" in label or "pseudo=true" in label or "exception=" in label:
		return False
	if len(s) % 3 != 0 or len(s) < 303 or re.search("[^ACGT]", s):
		return False
	if s[-3:] not in STOPS:
		return False
	return all(s[i:i+3] not in STOPS for i in range(0, len(s) - 3, 3))

def main():
	N = int(sys.argv[1]); out = sys.argv[2]
	seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
	rng = random.Random(seed)
	ids = all_ids()
	rng.shuffle(ids)
	got = 0; tried = 0; seen_seqs = set()
	with open(out, "w") as fo:
		for b in range(0, len(ids), 200):
			batch = ids[b:b+200]
			tried += len(batch)
			text = eutil("efetch.fcgi", dict(db="nuccore", id=",".join(batch),
			                                 rettype="fasta_cds_na", retmode="text"))
			byrec = {}
			for label, s in parse_fasta(text):
				s = s.upper()
				if valid_cds(label, s):
					acc = label.split("|")[1].split("_cds_")[0] if "|" in label else label.split()[0]
					byrec.setdefault(acc, []).append((label, s))
			for acc, lst in byrec.items():
				label, s = rng.choice(lst)
				if s in seen_seqs:
					continue
				seen_seqs.add(s)
				fo.write(">%s\n%s\n" % (label, s))
				got += 1
				if got >= N:
					break
			sys.stderr.write("tried %d records, %d CDS\n" % (tried, got))
			if got >= N:
				break
			time.sleep(0.4)
	sys.stderr.write("Done: %d CDS from %d records\n" % (got, tried))

if __name__ == "__main__":
	main()
