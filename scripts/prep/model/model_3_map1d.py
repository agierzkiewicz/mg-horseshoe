#!/usr/bin/env python3
"""model_3_map1d.py --- NON-RIGOROUS: the attractor is a thin arc W^u(p_*), sigma in [sigma_L, sigma_R]; the one-dimensional
model f(sigma) = arc coordinate of P(W(sigma)) (and f^2 for P-hat), unimodal with critical point c = -5.24.
Input: wu965.npz, fix965S.npz, att965.npz. Output: map1d.npz, map1d.png. Original script: hs3.py.
Copyright (C) 2026 Anna Gierzkiewicz. GNU GPL v3."""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
D=np.load('wu965.npz'); W=D['W']; sg=D['sg']; F=np.load('fix965S.npz'); lam=float(F['lam'])
At=np.load('att965.npz'); m=At['m']; Vt=At['Vt']
# arc tip: sigma_R = argmax p on sigma>0 (right tip)
pr=(W-m)@Vt[0]
pos=(sg>0)&(sg<30); sR=sg[pos][np.argmax(pr[pos])]; sL=lam*sR
print('sigma_R',sR,'sigma_L',sL)
arc=(sg>=sL)&(sg<=sR); Wa=W[arc]; sa=sg[arc]
print('arc points',arc.sum())
from scipy.spatial import cKDTree
tree=cKDTree(Wa)
def arcpos(s):
    """arc coordinate of W(s) and distance to arc"""
    i=np.searchsorted(sg,s); i=np.clip(i,0,len(sg)-1); dist,j=tree.query(W[i]); return sa[j],dist
grid=np.linspace(sL,sR,3000)
f,dist=arcpos(lam*grid)
f2,dist2=arcpos(lam*lam*grid)   # P^2: W(lam^2 s)
np.savez('map1d.npz',grid=grid,f=f,f2=f2,dist=dist,dist2=dist2,sL=sL,sR=sR)
print('max distance of image leaves to arc: P',dist.max(),' P^2',dist2.max())
fig,ax=plt.subplots(1,3,figsize=(15,4.3))
ax[0].plot(grid,f,'.',ms=1); ax[0].plot([sL,sR],[sL,sR],'k',lw=.5); ax[0].set_title('f (P) in the arc coordinate sigma')
ax[1].plot(grid,f2,'.',ms=1); ax[1].plot([sL,sR],[sL,sR],'k',lw=.5); ax[1].set_title('f² (P̂)')
ax[2].semilogy(grid,dist2,'.',ms=1); ax[2].set_title('distance of the P^2-image leaf to the arc')
for a in ax: a.set_xlabel('σ')
plt.tight_layout(); plt.savefig('map1d.png',dpi=120)
