"""Figure data (non-rigorous): crossings of the section S* = {3x(0) - x(-1) = 1.8} and principal components."""
import numpy as np
def crossings(x,N,K=64):
    # S*: 3x(t)-x(t-1)=1.8 upward; return segment samples x(t - j/K), j=0..K and times
    s=3*x[N:]-x[:-N]-1.8
    ks=np.where((s[:-1]<0)&(s[1:]>=0))[0]
    out=[];ts=[]
    st=N//K
    for k in ks:
        a=-s[k]/(s[k+1]-s[k]); i=k+N
        seg=(1-a)*x[i-np.arange(K+1)*st]+a*x[i+1-np.arange(K+1)*st]
        out.append(seg); ts.append((i+a-N)/N)  # time relative to start of integration window (history ends at index N)
    return np.array(out),np.array(ts)
att=np.load('attr.npy'); Ya,_=crossings(att,1024)
L=np.load('loops.npz')
YA,tA=crossings(L['A'],4096); YB,tB=crossings(L['B'],4096)
mu=Ya.mean(0); U,S,Vt=np.linalg.svd(Ya-mu,full_matrices=False)
np.savez('sstar.npz',Ya=(Ya-mu)@Vt[:3].T,YA=(YA-mu)@Vt[:3].T,YB=(YB-mu)@Vt[:3].T,tA=tA,tB=tB,tbA=L['tA'],tbB=L['tB'],
         x0a=Ya[:,0],x0A=YA[:,0],x0B=YB[:,0])
print(len(Ya),len(YA),len(YB)); print(np.round(tA,3)); print(np.round(L['tA'],3))
d=np.linalg.norm(np.diff(Ya,axis=0),axis=1); k=np.argmin(d); print('Pfix approx',k,d[k])
