"""Verify the AlphaFold model against the UniProt sequence, then report
per-residue pLDDT and phi/psi-derived secondary structure.
usage: python3 struct1.py <model.pdb> <query.fasta>
"""
import sys, math
from Bio.PDB import PDBParser, PPBuilder
from Bio.SeqUtils import seq1

pdb, fa = sys.argv[1], sys.argv[2]
st = PDBParser(QUIET=True).get_structure('m', pdb)
ch = st[0]['A']
res = [r for r in ch if r.id[0] == ' ']

seq_pdb = ''.join(seq1(r.get_resname()) for r in res)
seq_fa = ''.join(l.strip() for l in open(fa) if not l.startswith('>'))

print("== identity check ==")
print(f"residues in model : {len(res)}  (numbered {res[0].id[1]}-{res[-1].id[1]})")
print(f"UniProt sequence  : {len(seq_fa)}")
print(f"sequence identical: {seq_pdb == seq_fa}")
if seq_pdb != seq_fa:
    d = [i+1 for i,(a,b) in enumerate(zip(seq_pdb, seq_fa)) if a != b]
    print(f"  mismatches at: {d[:20]}")
gaps = [res[i+1].id[1]-res[i].id[1] for i in range(len(res)-1)]
print(f"numbering continuous: {set(gaps) == {1}}")
occ = sorted({a.get_occupancy() for r in res for a in r})
print(f"occupancies present : {occ}")

# ---- pLDDT (AlphaFold writes it into the B-factor column) ----
pl = [r['CA'].get_bfactor() for r in res]
n = len(pl)
print("\n== pLDDT ==")
print(f"mean {sum(pl)/n:.2f}   min {min(pl):.2f} (res {pl.index(min(pl))+1})   max {max(pl):.2f}")
bands = [('>90', lambda v: v > 90), ('70-90', lambda v: 70 < v <= 90),
         ('50-70', lambda v: 50 < v <= 70), ('<=50', lambda v: v <= 50)]
for name, f in bands:
    c = sum(1 for v in pl if f(v))
    print(f"  {name:<6} {c:4d}  {100*c/n:5.1f}%")

regions = [('N tail 1-68',1,68), ('linker 69-142',69,142), ('U1 143-228',143,228),
           ('U2 229-306',229,306), ('U3 307-384',307,384), ('C tail 385-454',385,454)]
print("\nmean pLDDT by region:")
for name,a,b in regions:
    w = pl[a-1:b]
    print(f"  {name:<16} {sum(w)/len(w):6.2f}   min {min(w):5.1f}  frac<70 {sum(1 for v in w if v<70)/len(w):.2f}")

print("\nruns of pLDDT < 70 (length >= 3):")
i = 0
while i < n:
    if pl[i] < 70:
        j = i
        while j+1 < n and pl[j+1] < 70: j += 1
        if j-i+1 >= 3:
            w = pl[i:j+1]
            print(f"  {i+1:3d}-{j+1:3d}  len {j-i+1:3d}  mean {sum(w)/len(w):5.1f}  seq {seq_fa[i:j+1]}")
        i = j+1
    else:
        i += 1

# ---- secondary structure from phi/psi ----
pp = PPBuilder().build_peptides(ch)
ang = {}
for p in pp:
    for r, (phi, psi) in zip(p, p.get_phi_psi_list()):
        if phi and psi:
            ang[r.id[1]] = (math.degrees(phi), math.degrees(psi))

def is_h(i):
    if i not in ang: return False
    phi, psi = ang[i]
    return -100 <= phi <= -30 and -80 <= psi <= -5
def is_e(i):
    if i not in ang: return False
    phi, psi = ang[i]
    return -180 <= phi <= -90 and (90 <= psi <= 180 or -180 <= psi <= -150)

ss = ''.join('H' if is_h(r.id[1]) else ('E' if is_e(r.id[1]) else '-') for r in res)
print("\n== secondary structure from phi/psi ==")
print(f"helix {ss.count('H')/n*100:.1f}%   extended {ss.count('E')/n*100:.1f}%   other {ss.count('-')/n*100:.1f}%")
print("\nhelices (length >= 5):")
i = 0
tot = 0
while i < n:
    if ss[i] == 'H':
        j = i
        while j+1 < n and ss[j+1] == 'H': j += 1
        L = j-i+1
        if L >= 5:
            tot += 1
            w = pl[i:j+1]
            print(f"  H{tot:<3d} {i+1:3d}-{j+1:3d}  len {L:3d}  pLDDT {sum(w)/len(w):5.1f}")
        i = j+1
    else:
        i += 1
print(f"\nextended segments (length >= 3): ", end='')
i = 0; segs = []
while i < n:
    if ss[i] == 'E':
        j = i
        while j+1 < n and ss[j+1] == 'E': j += 1
        if j-i+1 >= 3: segs.append(f"{i+1}-{j+1}")
        i = j+1
    else: i += 1
print(', '.join(segs) if segs else 'none')
print("\nSS string (60/line, starting at residue 1):")
for k in range(0, n, 60):
    print(f"  {k+1:3d} {ss[k:k+60]}")
