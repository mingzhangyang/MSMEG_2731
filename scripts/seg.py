import sys
seq="".join(l.strip() for l in open(sys.argv[1]) if not l.startswith(">"))
core=(142,384)
print("core region 143-384, helix-breaking residues (P/G) and their positions:")
brk=[(i+1,c) for i,c in enumerate(seq) if c in "PG" and core[0]<=i<core[1]]
print(brk)
print()
# charge pattern per unit: show units aligned
units={"U1 143-228":(142,228),"U2 229-306":(228,306),"U3 307-384":(306,384)}
for n,(a,b) in units.items():
    s=seq[a:b]
    print(n,"len",len(s))
    for i in range(0,len(s),30):
        seg=s[i:i+30]
        print("   %3d %s"%(a+i+1,seg))
print()
# net charge sliding window 20
for name,(a,b) in {"N 1-68":(0,68),"link 69-142":(68,142),"core 143-384":(142,384),"C 385-454":(384,454)}.items():
    s=seq[a:b]
    pos=sum(s.count(x) for x in "KR");neg=sum(s.count(x) for x in "DE")
    print("%-14s K+R=%2d  D+E=%2d  net=%+d  per100aa=%+.1f"%(name,pos,neg,pos-neg,100*(pos-neg)/len(s)))
