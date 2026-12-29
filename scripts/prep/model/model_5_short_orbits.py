#!/usr/bin/env python3
"""model_5_short_orbits.py --- NON-RIGOROUS: short periodic orbits of the 1D model f (period <= 12) do not come closer
than 0.046 to the critical point, hence the horseshoe is built from two long return loops to a small set X.
Input: map1d.npz. Original script: pairs.py. Copyright (C) 2026 Anna Gierzkiewicz. GNU GPL v3."""
import numpy as np
M=np.load('map1d.npz'); g=M['grid']; f=M['f']
c=g[np.argmax(f)]; print('critical point c =',c,' f(c)=',f.max())
F=lambda s: np.interp(s,g,f)
z=np.linspace(g[0],g[-1],400001)
res={}
for k in range(4,13):
    w=z.copy()
    for _ in range(k): w=F(w)
    r=w-z; idx=np.where(np.sign(r[:-1])!=np.sign(r[1:]))[0]
    orbs=[]
    for i in idx:
        s=z[i]; o=[s]
        for _ in range(k-1): o.append(F(o[-1]))
        o=np.array(o)
        if np.min(np.abs(o-o[0])[1:])<1e-6: continue   # lower period
        orbs.append((np.min(np.abs(o-c)), tuple(np.round(np.sort(o),4)), o))
    # unique orbits
    uniq={}
    for dmin,key,o in orbs: uniq[key]=(dmin,o)
    L=sorted(uniq.values(),key=lambda t:t[0])
    res[k]=L
    print(f'k={k}: {len(L)} orbits; closest to c: ',[round(t[0],4) for t in L[:6]])
# candidate pairs: same k, both close to c on opposite sides, other points close
for k in range(4,13):
    L=res[k]
    for i in range(len(L)):
        for j in range(i+1,len(L)):
            d1,o1=L[i]; d2,o2=L[j]
            if d1>0.05 or d2>0.05: continue
            i1=np.argmin(abs(o1-c)); i2=np.argmin(abs(o2-c))
            if np.sign(o1[i1]-c)==np.sign(o2[i2]-c): continue
            a=np.roll(o1,-i1); b=np.roll(o2,-i2)
            print(f'pair k={k}: dist to c {d1:.4f},{d2:.4f}; max separation of other points {np.max(np.abs(a[1:]-b[1:])):.4f}; points',np.round(a,3),np.round(b,3))
