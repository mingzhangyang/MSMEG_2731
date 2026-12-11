import sys
def crc64(s):
    # UniProt CRC64 (ISO polynomial)
    table=[]
    for i in range(256):
        l=i;part_h=0
        for j in range(8):
            rflag=l&1; l>>=1
            if part_h&1: l|=(1<<31)
            part_h>>=1
            if rflag: part_h^=0xd8000000
        table.append(part_h*(1<<32)+l)
    crcl=0;crch=0
    for c in s:
        shr=(crch&0xFF)<<24
        temp1h=crch>>8; temp1l=(crcl>>8)|shr
        idx=(crcl^ord(c))&0xFF
        crch=temp1h^(table[idx]>>32); crcl=temp1l^(table[idx]&0xffffffff)
    return "%08X%08X"%(crch,crcl)
seq="".join(l.strip() for l in open(sys.argv[1]) if not l.startswith(">"))
print(len(seq), crc64(seq))
m={'A':71.0788,'R':156.1875,'N':114.1038,'D':115.0886,'C':103.1388,'E':129.1155,'Q':128.1307,'G':57.0519,'H':137.1411,'I':113.1594,'L':113.1594,'K':128.1741,'M':131.1926,'F':147.1766,'P':97.1167,'S':87.0782,'T':101.1051,'W':186.2132,'Y':163.1760,'V':99.1326}
print(round(sum(m[a] for a in seq)+18.015,1))
