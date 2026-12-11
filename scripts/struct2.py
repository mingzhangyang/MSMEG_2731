"""Real solvent accessibility (Shrake-Rupley) on the AlphaFold model:
burial of the invariant and tryptophan positions, and whether the
invariant residues form one spatial cluster.
usage: python3 struct2.py <model.pdb>
"""
import sys, itertools
import numpy as np
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1

# Tien et al. 2013, theoretical maximum ASA per residue (A^2)
MAXASA = {'A':129,'R':274,'N':195,'D':193,'C':167,'E':223,'Q':225,'G':104,
          'H':224,'I':197,'L':201,'K':236,'M':224,'F':240,'P':159,'S':155,
          'T':172,'W':285,'Y':263,'V':174}

st = PDBParser(QUIET=True).get_structure('m', sys.argv[1])
ShrakeRupley().compute(st[0], level='R')
res = [r for r in st[0]['A'] if r.id[0] == ' ']
aa = {r.id[1]: seq1(r.get_resname()) for r in res}
rsa = {r.id[1]: 100 * r.sasa / MAXASA[seq1(r.get_resname())] for r in res}
plddt = {r.id[1]: r['CA'].get_bfactor() for r in res}
ca = {r.id[1]: r['CA'].get_coord() for r in res}

def call(v):
    return 'buried' if v < 20 else ('partly buried' if v < 40 else 'exposed')

INV = [145, 169, 224, 287, 301, 333, 362, 366]
TRP = [p for p in sorted(aa) if aa[p] == 'W']

print("== the 8 invariant positions (identical in all 9 homologs) ==")
print(f"{'pos':>5} {'aa':>3} {'rel.SASA%':>10} {'call':>14} {'pLDDT':>7}")
for p in INV:
    print(f"{p:>5} {aa[p]:>3} {rsa[p]:>10.1f} {call(rsa[p]):>14} {plddt[p]:>7.1f}")

print("\n== every tryptophan ==")
print(f"{'pos':>5} {'rel.SASA%':>10} {'call':>14} {'pLDDT':>7}   earlier helical-face guess")
guess = {195:'?(outside helix)', 224:'exposed?(outside helix)', 272:'-',
         286:'buried', 301:'exposed', 362:'buried'}
for p in TRP:
    print(f"{p:>5} {rsa[p]:>10.1f} {call(rsa[p]):>14} {plddt[p]:>7.1f}   {guess.get(p,'-')}")

print("\n== burial by region (mean relative SASA, ordered residues only) ==")
for name, a, b in [('N 1-53',1,53), ('54-68',54,68), ('69-142',69,142),
                   ('143-228',143,228), ('229-306',229,306), ('307-384',307,384),
                   ('385-454',385,454)]:
    w = [rsa[p] for p in range(a, b+1)]
    bur = sum(1 for v in w if v < 20)
    print(f"  {name:<10} mean {np.mean(w):5.1f}%   buried {bur:3d}/{len(w)}  ({100*bur/len(w):.0f}%)")

print("\n== do the invariant residues cluster in space? (CA-CA distances, A) ==")
d = {}
for i, j in itertools.combinations(INV, 2):
    d[(i,j)] = float(np.linalg.norm(ca[i]-ca[j]))
print("       " + "".join(f"{p:>7}" for p in INV))
for i in INV:
    row = "".join(f"{d.get((min(i,j),max(i,j)), 0.0):>7.1f}" for j in INV)
    print(f"{i:>6} {row}")
vals = list(d.values())
print(f"\n  mean pairwise distance {np.mean(vals):.1f} A, min {min(vals):.1f}, max {max(vals):.1f}")
# compare with random sets of 8 ordered residues
rng = np.random.default_rng(0)
ordered = [p for p in sorted(aa) if plddt[p] >= 70]
sims = []
for _ in range(2000):
    s = rng.choice(ordered, 8, replace=False)
    sims.append(np.mean([np.linalg.norm(ca[int(i)]-ca[int(j)])
                         for i, j in itertools.combinations(s, 2)]))
sims = np.array(sims)
z = (np.mean(vals) - sims.mean()) / sims.std()
print(f"  random 8 ordered residues: {sims.mean():.1f} +/- {sims.std():.1f} A")
print(f"  Z = {z:+.2f}  ({'clustered' if z < -2 else 'scattered, not a single site' if z > -2 else ''})")

print("\n== buried invariant/near-invariant hydrophobics, as a folding core? ==")
NEAR = [145,169,181,186,195,224,230,234,256,259,263,269,271,272,286,287,290,
        301,304,307,312,333,336,362,366,368,369]
b = [p for p in NEAR if rsa[p] < 20]
e = [p for p in NEAR if rsa[p] >= 40]
print(f"  of the 28 positions conserved in >=7 of 9: {len(b)} buried, {len(e)} exposed")
print(f"  buried : {', '.join(f'{aa[p]}{p}' for p in b)}")
print(f"  exposed: {', '.join(f'{aa[p]}{p}' for p in e)}")
