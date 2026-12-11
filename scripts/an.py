import sys
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from Bio import pairwise2
seq="".join(l.strip() for l in open(sys.argv[1]) if not l.startswith(">"))
pa=ProteinAnalysis(seq)
print("len",len(seq),"pI %.2f"%pa.isoelectric_point(),"GRAVY %.3f"%pa.gravy())
comp=pa.amino_acids_percent
print({k:round(v*100,1) for k,v in sorted(comp.items(),key=lambda x:-x[1])[:8]})
for name,(a,b) in {"N1-68":(0,68),"69-142":(68,142),"143-373":(142,373),"374-454":(373,454)}.items():
    s=seq[a:b];p=ProteinAnalysis(s)
    pos=sum(s.count(x) for x in "KR");neg=sum(s.count(x) for x in "DE")
    print(name,"pI %.2f"%p.isoelectric_point(),"P%%=%.0f R%%=%.0f A%%=%.0f"%(100*s.count('P')/len(s),100*s.count('R')/len(s),100*s.count('A')/len(s)),"net",pos-neg,"GRAVY %.2f"%p.gravy())
# KD hydropathy window 19
kd={'A':1.8,'R':-4.5,'N':-3.5,'D':-3.5,'C':2.5,'Q':-3.5,'E':-3.5,'G':-0.4,'H':-3.2,'I':4.5,'L':3.8,'K':-3.9,'M':1.9,'F':2.8,'P':-1.6,'S':-0.8,'T':-0.7,'W':-0.9,'Y':-1.3,'V':4.2}
w=19;mx=max(sum(kd[c] for c in seq[i:i+w])/w for i in range(len(seq)-w))
print("max KD19 window",round(mx,2),"(TM threshold ~1.6)")
print("Cys:",[i+1 for i,c in enumerate(seq) if c=='C'],"Trp:",[i+1 for i,c in enumerate(seq) if c=='W'])
# Walker A
import re
print("WalkerA GxxxxGK[ST]:",[m.start()+1 for m in re.finditer("G....GK[ST]",seq)],"P-loop [AG]....GK[ST]:",[m.start()+1 for m in re.finditer("[AG]....GK[ST]",seq)])
