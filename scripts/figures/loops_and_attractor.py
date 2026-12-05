"""Figure data (non-rigorous): the two loops integrated from the box centres (Heun scheme, step tau/4096 in the
original time) and a long trajectory on the attractor.  usage: python3 loops_and_attractor.py DATA_DIR"""
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
import sys
D=(sys.argv[1] if len(sys.argv)>1 else 'dane_hs2').rstrip('/')+'/'
p,nj=128,4; h=1/p; NN=9.65
idx=1+(p-1)*(nj+1)
def vec(name): return np.loadtxt(D+name,skiprows=1)
def g(w): return 4*w/(1+w**NN)
def hist(xb,m):           # history on [-1,0] with step h/m, from jets
    xs=np.empty(p*m+1); xs[-1]=xb[0]
    for j in range(1,p+1):
        c=xb[1+(j-1)*(nj+1):1+j*(nj+1)]
        for i in range(m):
            s=i*h/m; xs[p*m-j*m+i]=sum(c[q]*s**q for q in range(nj+1))
    return xs
def integ(x0hist,m,T):
    N=p*m; dt=1/N; steps=int(T*N); x=np.empty(N+1+steps); x[:N+1]=x0hist
    for k in range(N,N+steps):
        f1=-2*x[k]+g(x[k-N]); xp=x[k]+dt*f1
        x[k+1]=x[k]+dt/2*(f1-2*xp+g(x[k-N+1]))
    return x,N
names={'A':['X']+[f'A{i}' for i in range(1,7)]+['X'],'B':['X']+[f'B{i}' for i in range(1,8)]+['X']}
xb={n:vec(f'xbar_{n}.txt') for n in set(names['A']+names['B'])}
m=32
loops={}
for L,seq in names.items():
    ts=[0.0]; xs=[]; t0=0
    for a,b in zip(seq[:-1],seq[1:]):
        x,N=integ(hist(xb[a],m),m,8.5)
        tgt=np.array([xb[b][0],xb[b][idx]])
        k0=N+5*N; d=np.hypot(x[k0:]-tgt[0],x[k0-N:len(x)-N]-tgt[1]); k=k0+np.argmin(d)
        print(L,a,'->',b,'T=%.3f'%((k-N)/N),'dist=%.1e'%d.min())
        seg=x[N:k+1] if not xs else x[N+1:k+1]
        xs.append(seg); t0+=(k-N)/N; ts.append(t0)
    full=np.concatenate([hist(xb['X'],m)[:-1]]+xs)
    loops[L]=(full,ts,p*m)
np.savez('loops.npz',A=loops['A'][0],B=loops['B'][0],tA=loops['A'][1],tB=loops['B'][1])
# attractor
m2=8; x,N=integ(np.full(p*m2+1,0.5),m2,12000)
np.save('attr.npy',x[N*100:])
