import sys,re
f=sys.argv[1]
rows=[];sw={}
for l in open(f):
    if l.startswith('DIAGS '):
        t=l.split()
        a=float(t[1]); m=float(t[3]); fl=float(t[5]); pot=float(t[9]); tr=float(t[11]); cax=float(t[13]); cb=float(t[15]); g=float(t[17]); md=float(t[19]); faces=t[21]
        rows.append((a,m,fl,pot,tr,cax,cb,g,md,faces,' '.join(t[22:])[:80]))
    elif l.startswith('DIAGSW'):
        t=l.split(None,2); sw[float(t[1])]=l.strip()[:400]
m0=rows[0][1]
print("alpha=0 merit %.6e field %.6e"%(rows[0][1],rows[0][2]))
print("%-12s %-14s %-10s %-10s %-10s %-10s %-10s %s"%("alpha","merit/m0","pot","trace","cAx","cBnd","gauge","faces"))
for r in rows:
    a=r[0]
    if a==0 or abs(__import__('math').log2(a)-round(__import__('math').log2(a)))<1e-9 or a in sw:
        print("%-12.5e %-14.8f %-10.4e %-10.4e %-10.3e %-10.3e %-10.3e %s %s %s"%(a,r[1]/m0,r[3],r[4],r[5],r[6],r[7],r[9],r[10],"SW" if a in sw else ""))
