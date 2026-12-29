#!/usr/bin/env python3
"""model_4_horseshoe1d.py --- NON-RIGOROUS: a full horseshoe of the 1D model for P-hat = f^2 (intervals J1, J2) and the
sagitta of the arc; shows why thick sets cannot work (see README, prep). Input: map1d.npz, wu965.npz.
Original script: hs4.py. Copyright (C) 2026 Anna Gierzkiewicz. GNU GPL v3."""
import numpy as np
M=np.load('map1d.npz'); g=M['grid']; f2=M['f2']; d2=M['dist2']
F2=lambda s: np.interp(s,g,f2)
J1=(-17.0,-5.6); J2=(-4.8,2.3)
for nm,J in [('J1',J1),('J2',J2)]:
    s=np.linspace(*J,2000); im=F2(s)
    print(nm,J,' f2 range',im.min().round(3),im.max().round(3),' monotone:',np.all(np.diff(im)>0) or np.all(np.diff(im)<0),
          ' endpoints ->',F2(J[0]).round(3),F2(J[1]).round(3),' max leaf offset of image',np.interp(s,g,d2).max().round(4))
lo=min(J1[0],J2[0]); hi=max(J1[1],J2[1])
print('need each image to cover [',lo,',',hi,'] with margin')
# geometry: sagitta of arc boxes of length L in full space
D=np.load('wu965.npz'); W=D['W']; sg=D['sg']
arc=(sg>=M['sL'])&(sg<=M['sR']); Wa=W[arc]; sa=sg[arc]
def sag(a,b):
    sel=(sa>=a)&(sa<=b); X=Wa[sel]; A=X[0]; B=X[-1]; u=(B-A)/np.linalg.norm(B-A)
    R=(X-A)-np.outer((X-A)@u,u); return np.linalg.norm(B-A), np.linalg.norm(R,axis=1).max()
for L in [2.0,1.0,0.5]:
    out=[]
    for a in np.arange(-17,2.3,L):
        ch,sg_=sag(a,min(a+L,2.3)); out.append(sg_)
    print(f'box length {L}: number {len(out)}, sagitta max {max(out):.4f}, median {np.median(out):.4f}')
