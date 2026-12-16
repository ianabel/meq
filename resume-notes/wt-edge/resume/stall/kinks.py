import sys,math
f=sys.argv[1]
rows=[]
for l in open(f):
    if l.startswith('DIAGS '):
        t=l.split(); rows.append((float(t[1]),float(t[3])))
rows.sort()
d=dict(rows)
m0=d[0.0]
# uniform subgrids: 2^-k (1 + j/20)
print("k   spacing    max|d2|/h^2 (scaled merit)   ratio of neighbouring d2 (kink if one stands out)")
for k in range(0,13):
    base=2.0**-k; h=base/20
    xs=[base*(1+j/20) for j in range(-10,11)]
    ys=[d.get(x) for x in xs]
    if None in ys: 
        # find nearest keys
        ys=[]
        for x in xs:
            kk=min(d,key=lambda y:abs(y-x)); ys.append(d[kk] if abs(kk-x)<=1e-6*x else None)
    if None in ys: print(k,"missing"); continue
    ys=[y/m0 for y in ys]
    d2=[(ys[i+1]-2*ys[i]+ys[i-1])/h/h for i in range(1,len(ys)-1)]
    d3=[d2[i+1]-d2[i] for i in range(len(d2)-1)]
    mx=max(abs(x) for x in d2)
    # kink detection: third difference spikes
    med=sorted(abs(x) for x in d3)[len(d3)//2]
    spikes=[(xs[i+1],d3[i]) for i in range(len(d3)) if abs(d3[i])>8*med and abs(d3[i])>1e-9*mx]
    print("%2d %.3e  d2 range %.4e..%.4e  med|d3| %.2e  spikes %s"%(k,h,min(d2),max(d2),med,[("%.4e"%a,"%.2e"%b) for a,b in spikes][:6]))
