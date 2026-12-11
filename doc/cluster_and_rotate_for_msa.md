# Clustering and rotating circular sequences for multiple alignment

Goal: from a set of circular sequences, extract diverse, non-redundant clusters
and rotate each one to a common start, ready for multiple alignment (MSA).

## Strategy

**1. All-vs-all identities.** Run `circuclust -search` of the sequences against
themselves with `-maxaccepts` and `-maxrejects` larger than the number of
sequences. With a lower limit, hits are cut off and a missing pair no longer
means low identity.

**2. Greedy diverse clusters** (`py/msa_diverse_clusters.py`).

- Each remaining sequence is tried as a *center*. Its neighborhood is all
  remaining sequences with identity >= `--min_id` to it.
- *Members* are picked farthest-first: the next member is the one least similar
  to those already picked. This stops when every sequence left is > `--max_id`
  (97%) identical to a member. Those are *redundant*.
- A member has weight 1 if its nearest earlier member is <= `--full_id` (90%)
  identical, falling linearly to 0 at `--max_id`. The *effective size* of the
  cluster is the sum of the weights.
- The cluster with the largest effective size is extracted, its members and
  redundant sequences are eliminated, and the process repeats until no cluster
  has `--min_size` (4) members.
- *Overlaps* are sequences which are >= `--min_id` to the center of a cluster,
  but were already eliminated by an earlier cluster.

**3. Centroid.** The center is chosen for diversity and is often peripheral, so
the rotation uses a different sequence, the *centroid*: the member with fewest
missing identities to the other members, then the highest mean identity.

**4. Rotation** (`py/msa_rotate_clusters.py`). The members of each cluster are
rotated, and reverse-complemented if needed, to match the centroid of that
cluster, using `circuclust -search -rotated`. The centroid is left as it is.
Clusters are independent and may start at different places, so to merge clusters,
rotate the combined set to one centroid.

**Redundancy is already removed.** The rotated FASTA files have members only, so
no pair is > `--max_id` identical. For smaller alignments, either rerun step 2
with a lower `--max_id` (this can change the clusters; `--full_id` must be lower
than `--max_id`), or take the first N members by `rank` in `members.tsv`, which
is always a diverse subset.

## Usage

`msa_diverse_clusters.py` needs numpy (conda env `std`).
`msa_rotate_clusters.py` needs only core Python, and `circuclust` in the path.

```bash
circuclust -search seqs.fa -db seqs.fa -id 0.5 \
	-maxaccepts 100000 -maxrejects 100000 -tsvout allvsall.tsv

python ../py/msa_diverse_clusters.py allvsall.tsv PREFIX \
	--min_id 80 --full_id 90 --max_id 97 --min_size 4    # these are the defaults

python ../py/msa_rotate_clusters.py seqs.fa PREFIX OUTDIR
```

For Deltavirus, run from `bash/`:

```bash
./deltavirus_allvsall_pctid50.bash    # about 2 minutes
./deltavirus_msa_clusters.bash        # --min_id 60, 70, 80 and 85
./deltavirus_msa_rotate.bash 80       # the argument is min_id
```

## Output

| File | Contents |
|---|---|
| `PREFIX.clusters.tsv` | One line per cluster: sizes, overlaps, center, centroid, histogram of pairwise identities |
| `PREFIX.members.tsv` | Members in `rank` order with weights, then redundant sequences |
| `PREFIX.overlaps.tsv` | Overlaps, with the cluster that took each sequence |
| `OUTDIR/clusterN.fa` | Rotated members, centroid first, then in rank order |
| `OUTDIR/rotate.tsv` | Identity to the centroid, start and strand of each sequence |

## Choosing `--min_id`

`--min_id` limits the identity of members to the center, so two members can be
less similar than this. Set it near a valley in the distribution of all-vs-all
identities. Deltavirus (860 sequences) has one at about 79%, so 80 is a good
choice:

| `--min_id` | Clusters | Members | Redundant | Unassigned | Overlaps |
|---|---|---|---|---|---|
| 60 | 2 | 708 | 146 | 6 | 0 |
| 70 | 3 | 706 | 146 | 8 | 0 |
| 80 | 10 | 704 | 147 | 9 | 32 |
| 85 | 14 | 694 | 145 | 21 | 266 |
