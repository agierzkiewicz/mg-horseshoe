"""Figure of the paper (non-rigorous): the boxes of the horseshoe on the attractor.
Run after loops_and_attractor.py and section_pca.py."""
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':9})
S=np.load('sstar.npz'); L=np.load('loops.npz')
Ya,YA,YB=S['Ya'],S['YA'],S['YB']
cA,cB='#1f5fbf','#e07b00'
labA=['X']+[f'$A_{i}$' for i in range(1,7)]+['X']
labB=['X']+[f'$B_{i}$' for i in range(1,8)]+['X']
P=(YA[9]+2.04*YA[8])/3.04          # linear extrapolation of the fixed point P (multiplier -2.04)
fig=plt.figure(figsize=(10,7.8))
ax=fig.add_axes([0.06,0.42,0.43,0.53]); bx=fig.add_axes([0.57,0.42,0.41,0.53])
cx=fig.add_axes([0.06,0.07,0.92,0.26])
# (a)
ax.plot(Ya[:,0],Ya[:,1],'.',ms=1.0,color='0.65',zorder=0)
ax.plot(YA[1::2,0],YA[1::2,1],'o',mfc='none',mec=cA,ms=3.5,mew=.8)
ax.plot(YB[1::2,0],YB[1::2,1],'o',mfc='none',mec=cB,ms=3.5,mew=.8)
ax.plot(YA[::2,0],YA[::2,1],'s',color=cA,ms=6); ax.plot(YB[::2,0],YB[::2,1],'D',color=cB,ms=3.5)
ax.plot(*P[:2],'*',color='k',ms=9)
ax.annotate('$X$',YA[0,:2],xytext=(6,6),textcoords='offset points',fontsize=12,weight='bold')
ax.annotate('$A_1,B_1$',YA[2,:2],xytext=(8,-12),textcoords='offset points',fontsize=10)
ax.annotate('$A_2,B_2$',YA[4,:2],xytext=(-48,6),textcoords='offset points',fontsize=10)
ax.annotate('$P$ and boxes\n$A_3$–$A_6$, $B_3$–$B_7$',P[:2],xytext=(-0.62,-0.02),textcoords='data',fontsize=9,
            arrowprops=dict(arrowstyle='->',lw=.7))
ax.set_xlabel('PC1'); ax.set_ylabel('PC2'); ax.set_title('(a) the attractor on the section $S^*$ and the boxes')
# inset: X in own coordinates
ins=fig.add_axes([0.25,0.80,0.22,0.10])
w=2.6; e=np.linspace(-w,w,51)
for i in range(50):
    col=cA if 33<=i<=41 else (cB if 9<=i<=17 else '0.85')
    ins.add_patch(plt.Rectangle((e[i],-0.5),e[i+1]-e[i],1,fc=col,ec='white',lw=.3))
ins.set_xlim(-w*1.05,w*1.05); ins.set_ylim(-1,1.6); ins.set_yticks([])
ins.set_xticks([-2.6,0,2.6]); ins.tick_params(labelsize=7)
ins.text(-w,0.75,'$\\widehat P\\to B_1$',color=cB,fontsize=7); ins.text(0.5,0.75,'$\\widehat P\\to A_1$',color=cA,fontsize=7)
ins.set_xlabel('$z_1$ in $X$ [$10^{-5}$], 50 pieces',fontsize=7,labelpad=1)
# (b)
for Y,lab,col,mk,dy in ((YA,labA,cA,'s',-12),(YB,labB,cB,'D',6)):
    for k in range(3,len(lab)-1):
        q=Y[2*k]; bx.plot(q[0]-P[0],q[2],mk,color=col,ms=6 if mk=='s' else 4)
        bx.annotate(lab[k],(q[0]-P[0],q[2]),xytext=(4,dy),textcoords='offset points',color=col,fontsize=10)
bx.plot(0,P[2],'*',color='k',ms=11); bx.annotate('$P$',(0,P[2]),xytext=(-12,6),textcoords='offset points',fontsize=11)
bx.set_xscale('symlog',linthresh=2e-3); bx.set_xlim(-6e-3,0.15)
bx.set_xlabel('PC1 $-$ PC1$(P)$  (logarithmic scale outside $\\pm 0.002$)'); bx.set_ylabel('PC3')
bx.set_title('(b) passage near the fixed point $P$:\nescape along $W^u(P)$, factor $\\approx 4$ per step of $\\widehat P$')
# (c)
N=4096; tA=np.arange(len(L['A']))/N-1; tB=np.arange(len(L['B']))/N-1
cx.plot(2*tA,L['A'],color=cA,lw=1,label='loop A'); cx.plot(2*tB,L['B'],color=cB,lw=1,ls='--',label='loop B')
cx.axhline(1,color='0.5',lw=0.6,ls=':')
for t,lab in zip(L['tA'],labA): cx.axvline(2*t,color=cA,lw=0.5,alpha=.4); cx.text(2*t,1.42,lab,color=cA,ha='center',fontsize=8)
for t,lab in zip(L['tB'],labB): cx.axvline(2*t,color=cB,lw=0.5,alpha=.4); cx.text(2*t,1.52,lab,color=cB,ha='center',fontsize=8)
cx.set_xlim(-2,2*L['tB'][-1]+1); cx.set_ylim(0.3,1.6); cx.set_xlabel('$t$ (original time, $\\tau=2$)'); cx.set_ylabel('$x(t)$')
cx.legend(loc='lower left',fontsize=8,ncol=2)
cx.set_title('(c) time series of the loops; vertical lines: times of entering the consecutive boxes',fontsize=9)
fig.savefig('boxes_attractor.png',dpi=200); fig.savefig('boxes_attractor.pdf')
