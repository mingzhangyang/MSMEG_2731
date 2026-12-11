"""Do the three structural repeats superimpose, what are the molecule's
dimensions, and where does the surface charge sit?
usage: python3 struct3.py <model.pdb>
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

# structural repeats read off the helix pattern (long helix + short helix)
R = {'R1': (142, 216), 'R2': (217, 293), 'R3': (294, 369)}
print("== structural repeats, taken from the helix pattern ==")
for k, (a, b) in R.items():
    print(f"  {k}  {a}-{b}  ({b-a+1} aa)")

al = Align.PairwiseAligner(substitution_matrix=Align.substitution_matrices.load('BLOSUM62'),
                           open_gap_score=-11, extend_gap_score=-1, mode='global')

def pairs(k1, k2):
    a1, b1 = R[k1]; a2, b2 = R[k2]
    s1 = ''.join(aa[p] for p in range(a1, b1+1))
    s2 = ''.join(aa[p] for p in range(a2, b2+1))
    best = al.align(s1, s2)[0]
    out = []
    for (x0, x1), (y0, y1) in zip(best.aligned[0], best.aligned[1]):
        for d in range(x1-x0):
            out.append((a1+x0+d, a2+y0+d))
    return out, best.score

print("\n== superposition of the repeats on CA atoms ==")
for k1, k2 in [('R1','R2'), ('R1','R3'), ('R2','R3')]:
    pr, sc = pairs(k1, k2)
    fixed = [res[i]['CA'] for i, j in pr]
    moving = [res[j]['CA'] for i, j in pr]
    sup = Superimposer(); sup.set_atoms(fixed, moving)
    rot, tran = sup.rotran
    angle = np.degrees(np.arccos(np.clip((np.trace(rot)-1)/2, -1, 1)))
    print(f"  {k1} vs {k2}: {len(pr):3d} CA pairs  RMSD {sup.rms:5.2f} A   "
          f"seq score {sc:5.0f}   rotation to align {angle:5.1f} deg")

print("\n== dimensions ==")
def extent(label, lo, hi):
    P = np.array([ca[p] for p in range(lo, hi+1)])
    P = P - P.mean(0)
    _, s, vt = np.linalg.svd(P, full_matrices=False)
    proj = P @ vt.T
    ext = proj.max(0) - proj.min(0)
    n = hi-lo+1
    e2e = float(np.linalg.norm(ca[hi]-ca[lo]))
    print(f"  {label:<22} principal axes {ext[0]:6.1f} x {ext[1]:5.1f} x {ext[2]:5.1f} A"
          f"   end-to-end {e2e:6.1f} A   contour {1.5*n:6.0f} A straightness {e2e/(1.5*n):.2f}")
    return vt[0], ext

extent('ordered 54-454', 54, 454)
axis, _ = extent('repeat core 142-384', 142, 384)
extent('C-terminal 385-454', 385, 454)
D = max(float(np.linalg.norm(ca[i]-ca[j])) for i in ca for j in ca if i < j)
print(f"  largest CA-CA distance in the whole model: {D:.1f} A ({D/10:.1f} nm)")
Dord = max(float(np.linalg.norm(ca[i]-ca[j])) for i in ca for j in ca
           if i < j and plddt[i] >= 70 and plddt[j] >= 70)
print(f"  largest CA-CA distance, ordered part only : {Dord:.1f} A ({Dord/10:.1f} nm)")

print("\n== position of each repeat's centre along the long axis of the core ==")
core = np.array([ca[p] for p in range(142, 385)])
c0 = core.mean(0)
for k, (a, b) in R.items():
    cen = np.array([ca[p] for p in range(a, b+1)]).mean(0)
    print(f"  {k}: {float((cen-c0) @ axis):+7.1f} A   offset from axis "
          f"{float(np.linalg.norm((cen-c0) - ((cen-c0) @ axis)*axis)):5.1f} A")

print("\n== surface charge (exposed residues only, rel.SASA >= 40%) ==")
for name, a, b in [('N 1-53',1,53), ('54-141',54,141), ('R1 142-216',142,216),
                   ('R2 217-293',217,293), ('R3 294-369',294,369),
                   ('370-454',370,454)]:
    ex = [p for p in range(a, b+1) if rsa[p] >= 40]
    pos = sum(1 for p in ex if aa[p] in 'KR')
    neg = sum(1 for p in ex if aa[p] in 'DE')
    print(f"  {name:<12} exposed {len(ex):3d}   K/R {pos:3d}   D/E {neg:3d}   net {pos-neg:+4d}")

print("\n== is there a basic patch? exposed K/R and D/E projected on the long axis ==")
print("  (axis position in A, measured from the centre of the core)")
for lab, sel in [('K/R', 'KR'), ('D/E', 'DE')]:
    v = sorted(float((ca[p]-c0) @ axis) for p in ca
               if rsa[p] >= 40 and aa[p] in sel and plddt[p] >= 70)
    if v:
        print(f"  {lab}: n={len(v):3d}  range {v[0]:+7.1f} to {v[-1]:+7.1f}  "
              f"mean {np.mean(v):+6.1f}  median {np.median(v):+6.1f}")

print("\n== the 4 exposed conserved positions, as candidates for a functional surface ==")
for p in [169, 224, 271, 287]:
    d = float((ca[p]-c0) @ axis)
    print(f"  {aa[p]}{p}: rel.SASA {rsa[p]:5.1f}%  axis position {d:+7.1f} A  pLDDT {plddt[p]:.1f}")
    near = sorted((float(np.linalg.norm(ca[p]-ca[q])), q) for q in ca
                  if q != p and rsa[q] >= 30 and np.linalg.norm(ca[p]-ca[q]) < 12)
    print(f"      exposed neighbours within 12 A: "
          f"{', '.join(f'{aa[q]}{q}' for _, q in near[:10])}")
