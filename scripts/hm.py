import sys,math
seq="".join(l.strip() for l in open(sys.argv[1]) if not l.startswith(">"))
# Eisenberg consensus scale
e={'A':0.62,'R':-2.53,'N':-0.78,'D':-0.90,'C':0.29,'Q':-0.85,'E':-0.74,'G':0.48,'H':-0.40,'I':1.38,'L':1.06,'K':-1.50,'M':0.64,'F':1.19,'P':0.12,'S':-0.18,'T':-0.05,'W':0.81,'Y':0.26,'V':1.08}
def mu(s,ang):
    a=math.radians(ang);x=sum(e[c]*math.cos(i*a) for i,c in enumerate(s));y=sum(e[c]*math.sin(i*a) for i,c in enumerate(s));return math.hypot(x,y)/len(s)
w=18
# best angle per region
for name,(a,b) in {"N1-68":(0,68),"69-142":(68,142),"143-373":(142,373),"374-454":(373,454)}.items():
    s=seq[a:b];res=[]
    for ang in range(80,200,5):
        vals=[mu(s[i:i+w],ang) for i in range(len(s)-w)];res.append((sum(vals)/len(vals),ang))
    res.sort(reverse=True);print(name,"mean muH at best angle",res[0], "at100:",round([r for r in res if r[1]==100][0][0],3),"at180:",round([r for r in res if r[1]==180][0][0],3))
# random control
import random;random.seed(0)
s=list(seq[142:373]);ctrl=[]
for k in range(30):
    random.shuffle(s);t="".join(s);vals=[mu(t[i:i+w],100) for i in range(len(t)-w)];ctrl.append(sum(vals)/len(vals))
print("shuffled core mean muH@100: %.3f +- %.3f"%(sum(ctrl)/30,(sum((c-sum(ctrl)/30)**2 for c in ctrl)/30)**.5))
# simple helix propensity (Chou-Fasman Pa) profile, segments with no P/G runs
pa={'E':1.51,'M':1.45,'A':1.42,'L':1.21,'K':1.16,'F':1.13,'Q':1.11,'W':1.08,'I':1.08,'V':1.06,'D':1.01,'H':1.00,'R':0.98,'T':0.83,'S':0.77,'C':0.70,'Y':0.69,'N':0.67,'P':0.57,'G':0.57}
prof=[sum(pa[c] for c in seq[max(0,i-4):i+5])/len(seq[max(0,i-4):i+5]) for i in range(len(seq))]
segs=[];start=None
for i,v in enumerate(prof):
    if v>=1.05 and start is None:start=i
    if v<1.05 and start is not None:
        if i-start>=12:segs.append((start+1,i))
        start=None
if start is not None:segs.append((start+1,len(seq)))
print("helix-favourable segments (>=12aa):",segs)
print("frac residues in such segments: %.2f"%(sum(b-a+1 for a,b in segs)/len(seq)))
