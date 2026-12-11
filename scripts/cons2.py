import sys
from Bio import SeqIO, Align
from Bio.Align import substitution_matrices

ref = str(next(SeqIO.parse(sys.argv[1],'fasta')).seq)
homs = [(r.id, str(r.seq)) for r in SeqIO.parse(sys.argv[2],'fasta')]
al = Align.PairwiseAligner(); al.substitution_matrix = substitution_matrices.load('BLOSUM62')
al.open_gap_score=-11; al.extend_gap_score=-1; al.mode='local'
L=len(ref); cols=[[] for _ in range(L)]
for name,s in homs:
    a=al.align(ref,s)[0]
    for (r0,r1),(s0,s1) in zip(*a.aligned):
        for k in range(r1-r0): cols[r0+k].append(s[s0+k])

print("== positions identical in >=7 of the covered homologs (coverage >=7) ==")
hits=[]
for i,c in enumerate(cols):
    if len(c)>=7:
        same=sum(1 for x in c if x==ref[i])
        if same>=7: hits.append((i,ref[i],same,len(c)))
for i,r,s,cv in hits:
    ctx = ref[max(0,i-5):i] + '[' + r + ']' + ref[i+1:i+6]
    print("  %s%-4d %d/%d   %s" % (r,i+1,s,cv,ctx))

print("\n== the 7 invariant/near-invariant anchors mapped onto the 3 repeat units ==")
units=[('U1',142,228),('U2',228,306),('U3',306,384)]
for lab,a,b in units:
    ins=[(i+1,r,s,cv) for i,r,s,cv in hits if a<=i<b]
    print("  %s (%d-%d): %s" % (lab,a+1,b,
          ', '.join('%s%d(%d/%d, offset %d)'%(r,p,s,cv,p-a) for p,r,s,cv in ins) or 'none'))

print("\n== pairwise identity, actinobacteria only vs the rest ==")
acti=['A5U683','A0A051U6Q1','A0A060JFK3','A0A060ZP68','A0A066U6P4']
for name,s in homs:
    a=al.align(ref,s)[0]
    nid=ntot=0
    for (r0,r1),(s0,s1) in zip(*a.aligned):
        for k in range(r1-r0):
            ntot+=1
            if ref[r0+k]==s[s0+k]: nid+=1
    grp='Actinomycetota' if any(name.startswith(x) for x in acti) else 'outside'
    print("  %-14s %-42s %4.1f%% over %d aligned" % (grp,name[:42],100*nid/ntot,ntot))

print("\n== environment of the invariant tryptophans (W224, W301, W362) ==")
for p in (224,301,362):
    i=p-1
    print("  W%d  %s" % (p, ref[max(0,i-12):i]+'['+ref[i]+']'+ref[i+1:i+13]))
    print("       aligned residues in homologs: %s" % ''.join(cols[i]))
print("\n== what sits at the equivalent place in each unit (invariant K287, K333) ==")
for p in (287,333):
    i=p-1
    print("  K%d  %s   homologs: %s" % (p, ref[max(0,i-10):i]+'['+ref[i]+']'+ref[i+1:i+11], ''.join(cols[i])))
