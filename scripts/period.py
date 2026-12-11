import math,sys,random
seq="".join(l.strip() for l in open(sys.argv[1]) if not l.startswith(">"))
# Eisenberg hydrophobicity
e={'A':0.62,'R':-2.53,'N':-0.78,'D':-0.90,'C':0.29,'Q':-0.85,'E':-0.74,'G':0.48,'H':-0.40,'I':1.38,'L':1.06,'K':-1.50,'M':0.64,'F':1.19,'P':0.12,'S':-0.18,'T':-0.05,'W':0.81,'Y':0.26,'V':1.08}
def power(s,per):
    a=2*math.pi/per
    x=sum(e[c]*math.cos(i*a) for i,c in enumerate(s));y=sum(e[c]*math.sin(i*a) for i,c in enumerate(s))
    return (x*x+y*y)**.5/len(s)
regions={"69-142":(68,142),"143-228 (U1)":(142,228),"229-306 (U2)":(228,306),"307-384 (U3)":(306,384),"385-454":(384,454)}
print("periodicity power spectrum (higher = stronger repeat of hydrophobic face)")
print("region          per=3.50(coiled coil)  3.63(3-helix bundle)  3.67  3.90(hendecad)")
random.seed(3)
for name,(a,b) in regions.items():
    s=seq[a:b]
    vals=[power(s,p) for p in (3.50,3.63,3.67,3.90)]
    # background for per=3.5
    bg=[]
    for _ in range(300):
        t=list(s);random.shuffle(t);bg.append(power("".join(t),3.5))
    m=sum(bg)/len(bg);sd=(sum((v-m)**2 for v in bg)/len(bg))**.5
    best=max(((power(s,p),p) for p in [x/100 for x in range(320,420)]))
    print("%-14s %s   best period %.2f  Z(3.5)=%.1f"%(name," ".join("%.3f"%v for v in vals),best[1],(vals[0]-m)/sd))
# heptad register assignment for strongest region: find frame maximizing a/d hydrophobicity
print()
for name,(a,b) in regions.items():
    s=seq[a:b];bestf=None
    for f in range(7):
        ad=[s[i] for i in range(len(s)) if (i+f)%7 in (0,3)]
        sc=sum(e[c] for c in ad)/len(ad)
        if bestf is None or sc>bestf[0]: bestf=(sc,f,"".join(ad))
    print("%-14s heptad a/d mean hydrophobicity %.2f  frame %d"%(name,bestf[0],bestf[1]))
    print("                a/d residues: %s"%bestf[2])
