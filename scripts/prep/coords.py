"""NON-RIGOROUS preparation step: coordinate matrices C2_<B> of the boxes (in the scaled space D = diag(h^q)).

Columns: vector field f (z0), unstable vector u (z1, transported along the loops), projections of the
canonical vectors onto ker s_B and ker l_B (l_B = left unstable vector). Input: DPo_*.txt, fPo_*.txt, sopt_*.txt,
X_tangent.txt; output: coords_hs2.npz. Documentation only, not needed to verify the proof.
Copyright (C) 2026 Anna Gierzkiewicz. Licensed under the GNU GPL v3 (see LICENSE).
"""
import numpy as np
p=128;n=4;M=1+p*(n+1);h=1/p
def lm(f):
    with open(f) as fh: r,c=map(int,fh.readline().split()); return np.loadtxt(fh).reshape(r,c)
def lv(f):
    with open(f) as fh: fh.readline(); return np.loadtxt(fh)
ordk=np.array([0]+[q for j in range(p) for q in range(n+1)]); D=h**ordk.astype(float); Di=1/D
idx=1+(p-1)*(n+1); s=np.zeros(M); s[0]=3; s[idx]=-1
sig=Di*s
# boxes: name, point file, preimage (for vector field), successor(s)
boxes={'X':('X_center','chain0_6'),
       **{f'A{j}':(f'chain0_{j}',f'chain0_{j-1}') for j in range(1,7)},
       **{f'B{j}':(f'chain1_{j}',f'chain1_{j-1}') for j in range(1,8)}}
loops={'A':['X']+[f'A{j}' for j in range(1,7)]+['X'], 'B':['X']+[f'B{j}' for j in range(1,8)]+['X']}
# Jacobian used for step from box b: DP at the box centre (for X: at the branch point of the respective loop)
def A_of(name): return D[:,None]*lm(f'DPo_{name}.txt')*Di[None,:]
ua=lv('X_tangent.txt'); uX=D*ua; uX/=np.linalg.norm(uX)
for rep in range(3):
  U={'X':uX}; lam={}
  for L,seq in loops.items():
    u=uX.copy()
    for k in range(len(seq)-1):
        src=seq[k]; pt = ('chain0_0' if L=='A' else 'chain1_0') if src=='X' else boxes[src][0]
        w=A_of(pt)@u; l=np.linalg.norm(w); u=w/l; lam[(L,k)]=l
        if seq[k+1]!='X': U[seq[k+1]]=u
        else:
            print(f'loop {L}: returning tangent vs X tangent cos = {abs(u@uX):.10f}')
            if L=='A': uret=u*np.sign(u@uX)
    print(f'loop {L}: stretch factors', np.round([lam[(L,k)] for k in range(len(seq)-1)],3), ' product', np.prod([lam[(L,k)] for k in range(len(seq)-1)]))
  uX=uret
# left vectors: backward from X; l_X from loop A composite
def comp(L):
    seq=loops[L]; Cm=np.eye(M)
    for k in range(len(seq)-1):
        src=seq[k]; pt=('chain0_0' if L=='A' else 'chain1_0') if src=='X' else boxes[src][0]; Cm=A_of(pt)@Cm
    return Cm
CA=comp("A"); l=np.random.default_rng(0).random(M)   # any start vector: 4 steps of the power method
for _ in range(4): l=CA.T@l; l/=np.linalg.norm(l)
lX=l; Lv={'X':lX}
for L,seq in loops.items():
    l=lX.copy()
    for k in range(len(seq)-2,0,-1):
        src=seq[k]; l=A_of(boxes[src][0]).T@l; l/=np.linalg.norm(l); Lv[src]=l
# coordinates
C2={}
for b in ['X']+[f'A{j}' for j in range(1,7)]+[f'B{j}' for j in range(1,8)]:
    pre=boxes[b][1]; f=D*lv(f'fPo_{pre}.txt'); sig=Di*lv(f'sopt_{b}.txt'); f/=np.linalg.norm(f)
    Bm=np.column_stack([f,U[b]]); Lm=np.vstack([sig,Lv[b]]); Pi=np.eye(M)-Bm@np.linalg.solve(Lm@Bm,Lm)
    j1=int(np.argmax(np.abs(sig))); w2=np.abs(Lv[b]).copy(); w2[j1]=0; j2=int(np.argmax(w2))
    keep=[j for j in range(M) if j not in (j1,j2)]
    C=np.column_stack([f,U[b],Pi[:,keep]]); C2[b]=C
    print(b,'cond',f'{np.linalg.cond(C):.1f}', ' sigma.u =',f'{sig@U[b]:.1e}')
np.savez('coords_hs2.npz',**{k:v for k,v in C2.items()})
# linear structure of each covering step
for L,seq in loops.items():
    for k in range(len(seq)-1):
        src,dst=seq[k],seq[k+1]; pt=('chain0_0' if L=='A' else 'chain1_0') if src=='X' else boxes[src][0]
        B=np.linalg.solve(C2[dst],A_of(pt)@C2[src])
        print(f'{L}: {src}->{dst}: B11={B[1,1]:9.3f} |Bss|={np.abs(B[2:,2:]).sum(1).max():.3f} |B1s|={np.abs(B[1,2:]).sum():.1e} |Bs1|={np.abs(B[2:,1]).max():.1e}')
