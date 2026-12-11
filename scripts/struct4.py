"""Where the long axis really ends, how the helices pack, and whether the
exposed conserved patch is repeated once per unit.
usage: python3 struct4.py <model.pdb>
"""
import sys
import numpy as np
from Bio.PDB import PDBParser, Superimposer
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1
from Bio import Align

st = PDBParser(QUIET=True).get_structure('m', sys.argv[1])
ShrakeRupley().compute(st[0], level='R')
res = {r.id[1]: r for r in st[0]['A'] if r.id[0] == ' '}
aa = {p: seq1(r.get_resname()) for p, r in res.items()}
ca = {p: r['CA'].get_coord() for p, r in res.items()}
plddt = {p: r['CA'].get_bfactor() for p, r in res.items()}
MAXASA = {'A':129,'R':274,'N':195,'D':193,'C':167,'E':223,'Q':225,'G':104,
          'H':224,'I':197,'L':201,'K':236,'M':224,'F':240,'P':159,'S':155,
          'T':172,'W':285,'Y':263,'V':174}
rsa = {p: 100*r.sasa/MAXASA[aa[p]] for p, r in res.items()}

print("== which residues are the two far ends? ==")
best = max(((float(np.linalg.norm(ca[i]-ca[j])), i, j)
            for i in ca for j in ca if i < j), key=lambda t: t[0])
print(f"  longest CA-CA: {aa[best[1]]}{best[1]} to {aa[best[2]]}{best[2]} = {best[0]:.1f} A"
      f"  (pLDDT {plddt[best[1]]:.0f} and {plddt[best[2]]:.0f})")
for lo, hi, lab in [(54,454,'ordered 54-454'), (69,454,'69-454'),
                    (87,454,'first helix to end'), (142,384,'repeat core 142-384'),
                    (142,454,'core + C term')]:
    sub = [p for p in range(lo, hi+1) if plddt[p] >= 70]
    d = max(float(np.linalg.norm(ca[i]-ca[j])) for i in sub for j in sub if i < j)
    print(f"  {lab:<22} max CA-CA {d:6.1f} A = {d/10:4.1f} nm")

HEL = [('H1',87,114),('H2',119,134),('H3',142,190),('H4',195,211),('H5',217,267),
       ('H6',272,288),('H7',294,341),('H8',348,365),('H9',370,389),
       ('H10',397,422),('H11',426,453)]
print("\n== helix packing: number of CA pairs closer than 10 A ==")
print("      " + "".join(f"{h[0]:>6}" for h in HEL))
for n1,a1,b1 in HEL:
    row = ""
    for n2,a2,b2 in HEL:
        if n1 == n2:
            row += f"{'-':>6}"; continue
        c = sum(1 for i in range(a1,b1+1) for j in range(a2,b2+1)
                if np.linalg.norm(ca[i]-ca[j]) < 10)
        row += f"{c:>6}"
    print(f"{n1:>5} {row}")

# map the conserved exposed positions through the repeat superposition
R = {'R1': (142, 216), 'R2': (217, 293), 'R3': (294, 369)}
al = Align.PairwiseAligner(substitution_matrix=Align.substitution_matrices.load('BLOSUM62'),
                           open_gap_score=-11, extend_gap_score=-1, mode='global')
def mapping(k1, k2):
    a1,b1 = R[k1]; a2,b2 = R[k2]
    s1 = ''.join(aa[p] for p in range(a1,b1+1))
    s2 = ''.join(aa[p] for p in range(a2,b2+1))
    bst = al.align(s1, s2)[0]
    m = {}
    for (x0,x1),(y0,y1) in zip(bst.aligned[0], bst.aligned[1]):
        for d in range(x1-x0):
            m[a1+x0+d] = a2+y0+d
    return m

m12, m13 = mapping('R1','R2'), mapping('R1','R3')
m21 = {v:k for k,v in m12.items()}
print("\n== is the exposed conserved patch repeated once per unit? ==")
print("  equivalent positions found by superimposing the repeats:")
def patch(p):
    nb = [q for q in ca if q != p and rsa[q] >= 30
          and np.linalg.norm(ca[p]-ca[q]) < 12]
    b = sum(1 for q in nb if aa[q] in 'KR')
    ac = sum(1 for q in nb if aa[q] in 'DE')
    return len(nb), b, ac, ''.join(sorted(aa[q] for q in nb if aa[q] in 'KRDE'))
for anchor in (169, 224):
    eq = [('R1', anchor), ('R2', m12.get(anchor)), ('R3', m13.get(anchor))]
    print(f"\n  R1 {aa[anchor]}{anchor}:")
    for lab, p in eq:
        if p is None:
            print(f"    {lab}: no equivalent in the alignment"); continue
        n, b, acd, s = patch(p)
        print(f"    {lab}: {aa[p]}{p:<4} rel.SASA {rsa[p]:5.1f}%  "
              f"exposed neighbours {n:2d}  K/R {b:2d}  D/E {acd:2d}  [{s}]")
for anchor in (271, 287):
    back = m21.get(anchor)
    print(f"\n  R2 {aa[anchor]}{anchor}: equivalent in R1 = "
          f"{aa[back]}{back} (rel.SASA {rsa[back]:.1f}%)" if back else
          f"\n  R2 {aa[anchor]}{anchor}: no equivalent in R1")
    for lab, p in [('R1', back), ('R2', anchor), ('R3', m13.get(back) if back else None)]:
        if p is None: continue
        n, b, acd, s = patch(p)
        print(f"    {lab}: {aa[p]}{p:<4} rel.SASA {rsa[p]:5.1f}%  "
              f"exposed neighbours {n:2d}  K/R {b:2d}  D/E {acd:2d}  [{s}]")

print("\n== arginine/lysine density along the surface, per repeat ==")
for k,(a,b) in R.items():
    ex = [p for p in range(a,b+1) if rsa[p] >= 40]
    print(f"  {k}: exposed K/R at " +
          ', '.join(f'{aa[p]}{p}' for p in ex if aa[p] in 'KR'))
