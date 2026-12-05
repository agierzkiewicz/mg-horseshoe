"""NON-RIGOROUS preparation step: time-optimal sections along both loops.

s_X is the left eigenvector (eigenvalue 1) of the monodromy of loop A, normalised by s.f = 1; the section
vectors of the other boxes are transported backwards, s_src = V_src^T s_dst. Input: V_*.txt, fP_*.txt, point files
(from jacobians.cpp); output: sopt_<B>.txt. Documentation only, not needed to verify the proof.
Copyright (C) 2026 Anna Gierzkiewicz. Licensed under the GNU GPL v3 (see LICENSE).
"""
import numpy as np
p=128;n=4;M=1+p*(n+1)
def lm(f):
    with open(f) as fh: r,c=map(int,fh.readline().split()); return np.loadtxt(fh).reshape(r,c)
def lv(f):
    with open(f) as fh: fh.readline(); return np.loadtxt(fh)
A=['chain0_0']+[f'chain0_{j}' for j in range(1,7)]   # loop A sources (X branch point, A1..A6)
B=['chain1_0']+[f'chain1_{j}' for j in range(1,8)]
V={nm:lm(f'V_{nm}.txt') for nm in A+B}
W=np.eye(M)
for nm in A: W=V[nm]@W
w,L=np.linalg.eig(W.T); i1=np.argmin(abs(w-1)); print('eigenvalue closest to 1 (loop A composite):',w[i1])
sX=np.real(L[:,i1]); fX=lv('fP_chain0_6.txt'); sX/= (sX@fX)
s={'X':sX}
# backward transport along loops: s_src = V_src^T s_dst
namesA=['X']+[f'A{j}' for j in range(1,7)]; namesB=['X']+[f'B{j}' for j in range(1,8)]
WB=np.eye(M)
for nm in B: WB=V[nm]@WB
wb,LB=np.linalg.eig(WB.T); jb=np.argmin(abs(wb-1)); sXB=np.real(LB[:,jb]); sXB/=(sXB@fX)
print('loop B eigenvalue closest to 1:',wb[jb],'  |sX_A - sX_B|/|sX| =',np.abs(sXB-sX).max()/np.abs(sX).max())
for names,srcs,sstart in ((namesA,A,sX),(namesB,B,sXB)):
    sd=sstart
    for k in range(len(names)-1,0,-1):
        sd=V[srcs[k]].T@sd; s[names[k]]=sd
    chk=V[srcs[0]].T@sd; print('consistency at X:', np.abs(chk-sstart).max()/np.abs(sstart).max())
pts={'X':'X_center',**{f'A{j}':f'chain0_{j}' for j in range(1,7)},**{f'B{j}':f'chain1_{j}' for j in range(1,8)}}
pre={'X':'chain0_6',**{f'A{j}':f'chain0_{j-1}' for j in range(1,7)},**{f'B{j}':f'chain1_{j-1}' for j in range(1,8)}}
for b in s:
    f=lv(f'fP_{pre[b]}.txt'); x=lv(f'{pts[b]}.txt')
    print(b,'s.f =',round(s[b]@f,6),' |s|=',np.linalg.norm(s[b]).round(3))
    open(f'sopt_{b}.txt','w').write(f'{M}\n'+'\n'.join('%.17g'%v for v in s[b])+'\n')
