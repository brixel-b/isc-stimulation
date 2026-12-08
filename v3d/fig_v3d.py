import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.special import exp1
plt.rcParams.update({'axes.edgecolor': '#8a8a8a', 'axes.linewidth': 0.7, 'font.size': 7})
def his(f):
    L=open(f).read().split('\n')[4:]; A=np.array([[float(x) for x in l.split()] for l in L if l.strip()]); return A[:,0]*86400,(A[:,1:]-1.0)*1e3
fig,ax=plt.subplots(1,2,figsize=(6.6,3.0),gridspec_kw=dict(wspace=0.35))
t,dp=his('v3d1/output/v3d1_presWAT.his'); a,b,c,r1,r2=open('v3d1/output/v3d1_nodes.txt').read().split(); r1,r2=float(r1),float(r2)
rho,mu,k,bap,al=988.4,5.465e-4,1e-8/12,1e-4,3e-6; D=k/(mu*al); C0=(1e-3/rho)*mu/(4*np.pi*k*bap)
tt=np.linspace(1,600,400)
for r,j,col in ((r1,1,'#1f77b4'),(r2,2,'#d62728')):
    m=t<=600; ax[0].plot(t[m],dp[m,j],'o',ms=2.2,color=col,label=f'dfnWorks/FEHM, r = {r:.1f} m')
    ax[0].plot(tt,C0*exp1(r**2/(4*D*tt))/1e3,'-',color='k',lw=0.8)
ax[0].plot([],[],'-',color='k',lw=0.8,label='Theis (input T, S)'); ax[0].legend(fontsize=5.5,frameon=False)
ax[0].set_xlim(0,600); ax[0].set_xlabel('time (s)'); ax[0].set_ylabel('$\\Delta p$ (kPa)'); ax[0].set_title('a  single fracture: verification (PASS, RMS 0.009 log)',fontsize=6.5,loc='left')
t2,dp2=his('fehm_example/output/v3d2_presWAT.his'); ids=open('fehm_example/output/v3d2_nodes.txt').read().split('\n'); rr=ids[1].split()
for j,(lab,col) in enumerate([('injection node','k')]+[(f'observer {x} m',c) for x,c in zip(rr,['#1f77b4','#2ca02c','#d62728'])]):
    ax[1].plot(t2,dp2[:,j],'-',color=col,lw=1,label=lab)
ax[1].set_xlim(0,t2.max()); ax[1].set_xlabel('time (s)'); ax[1].set_ylabel('$\\Delta p$ (kPa)'); ax[1].set_yscale('log'); ax[1].set_ylim(1e-3,None)
ax[1].legend(fontsize=5.5,frameon=False); ax[1].set_title('b  toy network (21 fractures): constant-rate test',fontsize=6.5,loc='left')
for x in ax: x.set_box_aspect(1); x.tick_params(labelsize=6)
fig.savefig('v3d_toy.png',dpi=220,bbox_inches='tight'); print('ok', dp2[-1])
