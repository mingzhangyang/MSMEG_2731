import sys
from Bio import SeqIO, Align
from Bio.Align import substitution_matrices

ref = str(next(SeqIO.parse(sys.argv[1],'fasta')).seq)
homs = [(r.id, str(r.seq)) for r in SeqIO.parse(sys.argv[2],'fasta')]

al = Align.PairwiseAligner()
al.substitution_matrix = substitution_matrices.load('BLOSUM62')
al.open_gap_score = -11
al.extend_gap_score = -1
al.mode = 'local'

L = len(ref)
# cols[i] = list of residues from homologs aligned to ref position i
cols = [[] for _ in range(L)]
print("homolog                                    score  alnlen  %id   ref span")
for name, s in homs:
    a = al.align(ref, s)[0]
    rb, sb = a.aligned          # arrays of blocks
    nid = ntot = 0
    lo, hi = 10**9, -1
    for (r0,r1),(s0,s1) in zip(rb, sb):
        for k in range(r1-r0):
            ri = r0+k; si = s0+k
            cols[ri].append(s[si])
            ntot += 1
            if ref[ri] == s[si]: nid += 1
        lo = min(lo, r0); hi = max(hi, r1)
    print("%-42s %5d  %5d  %4.1f  %d-%d" % (name[:42], a.score, ntot, 100.0*nid/ntot, lo+1, hi))

n = len(homs)
print("\n== per-position conservation on A0QVX6 (coverage >=7 of %d) ==" % n)
cons = []
for i,c in enumerate(cols):
    if len(c) >= 7:
        same = sum(1 for x in c if x == ref[i])
        cons.append((i, ref[i], same, len(c)))
# strictly invariant across all covered homologs
inv = [(i,r) for i,r,s,cv in cons if s == cv and cv >= 7]
print("invariant positions (identical in every covered homolog): %d" % len(inv))
# print as runs
runs=[]
for i,r in inv:
    if runs and i == runs[-1][-1][0]+1: runs[-1].append((i,r))
    else: runs.append([(i,r)])
for run in runs:
    print("  %d-%d  %s" % (run[0][0]+1, run[-1][0]+1, ''.join(r for _,r in run)))

print("\n== conserved blocks: >=80%% identity, window of 5+, shown with ref context ==")
score = [0.0]*L
covg  = [0]*L
for i,r,s,cv in cons:
    score[i] = s/cv; covg[i] = cv
i = 0
while i < L:
    if score[i] >= 0.8 and covg[i] >= 7:
        j = i
        while j+1 < L and score[j+1] >= 0.8 and covg[j+1] >= 7: j += 1
        if j-i+1 >= 5:
            print("  %3d-%3d  %s   (mean id %.0f%%, cov %d-%d)" % (
                i+1, j+1, ref[i:j+1], 100*sum(score[i:j+1])/(j-i+1), min(covg[i:j+1]), max(covg[i:j+1])))
        i = j+1
    else:
        i += 1

print("\n== coverage profile by region ==")
for a,b,lab in [(0,68,'N tail 1-68'),(68,142,'linker 69-142'),(142,228,'U1 143-228'),
                (228,306,'U2 229-306'),(306,384,'U3 307-384'),(384,454,'C tail 385-454')]:
    cv=[len(c) for c in cols[a:b]]
    sc=[score[k] for k in range(a,b) if covg[k]>=7]
    print("  %-16s mean coverage %.1f/%d, positions covered>=7: %d/%d, mean id there %.0f%%" % (
        lab, sum(cv)/len(cv), n, len(sc), b-a, 100*sum(sc)/len(sc) if sc else 0))
