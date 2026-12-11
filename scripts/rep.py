import sys
from Bio import Align
from Bio.Align import substitution_matrices
seq="".join(l.strip() for l in open(sys.argv[1]) if not l.startswith(">"))
al=Align.PairwiseAligner(mode="local");al.substitution_matrix=substitution_matrices.load("BLOSUM62");al.open_gap_score=-10;al.extend_gap_score=-1
# self-alignment excluding diagonal: align core vs itself shifted
core=seq[130:390]
best=[]
for shift in range(40,130):
    a=al.align(core[:len(core)-shift],core[shift:])[0]
    best.append((a.score,shift))
best.sort(reverse=True)
print("top shifts",best[:6])
import random
# shuffle control
scores=[]
for i in range(50):
    s=list(core);random.shuffle(s);s="".join(s)
    scores.append(max(al.align(s[:len(s)-77],s[77:])[0].score for _ in [0]))
print("shuffle mean %.1f max %.1f"%(sum(scores)/len(scores),max(scores)))
sh=best[0][1]
a=al.align(core[:len(core)-sh],core[sh:])[0]
print(a)
