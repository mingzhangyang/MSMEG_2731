import sys
from Bio import SeqIO
kd = {'A':1.8,'R':-4.5,'N':-3.5,'D':-3.5,'C':2.5,'Q':-3.5,'E':-3.5,'G':-0.4,'H':-3.2,
      'I':4.5,'L':3.8,'K':-3.9,'M':1.9,'F':2.8,'P':-1.6,'S':-0.8,'T':-0.7,'W':-0.9,'Y':-1.3,'V':4.2}
ref = str(next(SeqIO.parse(sys.argv[1],'fasta')).seq)
import statistics
allm = statistics.mean(kd[c] for c in ref)
print("mean Kyte-Doolittle over whole protein: %.2f" % allm)
print("\nsame-helical-face test: residues at i+/-3,4,7,11 share a face on an alpha helix")
print("pos  res   face partners                        mean KD(face)  mean KD(off-face)")
for p in (195,224,272,286,301,362):
    i = p-1
    face_off  = [-11,-7,-4,-3,3,4,7,11]
    off_off   = [-9,-8,-6,-5,-2,-1,1,2,5,6,8,9]
    f = [ref[i+d] for d in face_off if 0 <= i+d < len(ref)]
    o = [ref[i+d] for d in off_off  if 0 <= i+d < len(ref)]
    print("W%-4d %s   %-34s  %+6.2f        %+6.2f" % (
        p, ref[i], ''.join(f), statistics.mean(kd[c] for c in f), statistics.mean(kd[c] for c in o)))

print("\ncharged/polar fraction on each Trp face (R,K,D,E,N,Q,S,T,H):")
pol=set('RKDENQSTH')
for p in (195,224,272,286,301,362):
    i=p-1
    f=[ref[i+d] for d in (-11,-7,-4,-3,3,4,7,11) if 0<=i+d<len(ref)]
    print("  W%-4d %s  -> %d/%d polar" % (p,''.join(f),sum(1 for c in f if c in pol),len(f)))

print("\nTrp count per repeat unit and per tail:")
for a,b,lab in [(0,68,'N 1-68'),(68,142,'linker 69-142'),(142,228,'U1 143-228'),
                (228,306,'U2 229-306'),(306,384,'U3 307-384'),(384,454,'C 385-454')]:
    seg=ref[a:b]
    print("  %-16s W=%d  F=%d  Y=%d  C=%d  len=%d" % (lab,seg.count('W'),seg.count('F'),seg.count('Y'),seg.count('C'),b-a))

print("\nG..P / GxxP turn elements in each unit (candidate conserved surface turn):")
import re
for a,b,lab in [(142,228,'U1'),(228,306,'U2'),(306,384,'U3')]:
    seg=ref[a:b]
    for m in re.finditer(r'G.{1,2}P', seg):
        print("  %s  %d-%d  %s" % (lab, a+m.start()+1, a+m.end(), m.group()))
