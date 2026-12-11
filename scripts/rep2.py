import sys,random
from Bio import Align
from Bio.Align import substitution_matrices
seq="".join(l.strip() for l in open(sys.argv[1]) if not l.startswith(">"))
al=Align.PairwiseAligner(mode="local");al.substitution_matrix=substitution_matrices.load("BLOSUM62");al.open_gap_score=-11;al.extend_gap_score=-1
def z(a,b,n=200):
    s=al.align(a,b)[0].score
    sc=[]
    for i in range(n):
        x=list(b);random.shuffle(x);sc.append(al.align(a,"".join(x))[0].score)
    m=sum(sc)/n;sd=(sum((v-m)**2 for v in sc)/n)**.5
    return s,(s-m)/sd
random.seed(1)
W=[i+1 for i,c in enumerate(seq) if c=='W'];print("W",W)
units={"U1":seq[150:228],"U2":seq[228:306],"U3":seq[306:384]}
for k,v in units.items():print(k,v)
for a in units:
  for b in units:
    if a<b:
      s,zz=z(units[a],units[b]);print(a,b,"score",s,"Z %.1f"%zz)
      print(al.align(units[a],units[b])[0])
