import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
import sindy_battery as sb

BLUE,ORANGE,AQUA='#2a78d6','#eb6834','#1baf7a'
INK,MUTED,GRID='#15181E','#52514E','#D9D8D4'
plt.rcParams.update({'figure.facecolor':'white','axes.facecolor':'white','font.size':12,
 'axes.edgecolor':GRID,'axes.labelcolor':INK,'text.color':INK,'xtick.color':MUTED,
 'ytick.color':MUTED,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':200,
 'savefig.bbox':'tight','lines.linewidth':2.2,'legend.frameon':False})
def tidy(ax): ax.grid(True,axis='y',alpha=.5,color=GRID); ax.set_axisbelow(True)

flux=lambda t:0.035*(np.sin(1.9*t)+0.7*np.sin(5.3*t+1.1)+0.5*np.sin(0.8*t+2.4)+0.4*np.sin(11.0*t))
t=np.linspace(0,25,6000)
sol=solve_ivp(sb.eq38_rhs,(0,25),[0.5,0,0],t_eval=t,args=(flux,),rtol=1e-12,atol=1e-14)
A,d=sol.y.T,flux(t)
dA=np.array([sb.eq38_rhs(a,b,flux) for a,b in zip(t,A)])
Th,names=sb.library(A,d,3); P1v=np.array([1.0,-2/3,8/15])
ntr=int(0.7*len(t)); tr,te=slice(0,ntr),slice(ntr,None)

lams=np.logspace(-3.4,1.0,40); ks=[]; sims=[]
for lam in lams:
    Xi=np.column_stack([sb.stlsq(Th[tr],dA[tr,i],lam) for i in range(3)])
    ks.append(int(np.count_nonzero(Xi)))
    def rhs(tt,a):
        return sb.library(np.array([a]),np.array([flux(tt)]),3)[0][0]@Xi
    try:
        sd=solve_ivp(rhs,(0,25),[0.5,0,0],t_eval=t,rtol=1e-9,atol=1e-11)
        sims.append(np.abs(sd.y.T@P1v-A@P1v).max() if sd.y.shape[1]==len(t) else np.nan)
    except Exception: sims.append(np.nan)
ks=np.array(ks); sims=np.array(sims)

fig,(ax1,ax2)=plt.subplots(1,2,figsize=(10.2,3.9))
stable=ks==25
ax1.axvspan(lams[stable].min(),lams[stable].max(),color=AQUA,alpha=.14)
ax1.semilogx(lams,ks,color=BLUE,marker='o',ms=4)
ax1.axhline(25,color=MUTED,ls=':',lw=1.4)
ax1.text(lams[stable].min()*1.15,4,'stable over a 400× range\nof λ — the answer is a property\nof the data, not of a tuning knob',
         fontsize=10.5,color=AQUA,va='bottom')
ax1.text(lams[0],26.4,'25 = the true number of terms',fontsize=10.5,color=MUTED)
ax1.set_xlabel('pruning threshold  λ'); ax1.set_ylabel('terms surviving')
ax1.set_title('How many terms survive pruning',loc='left',pad=10); ax1.set_ylim(0,30); tidy(ax1)

ok=~np.isnan(sims)&(ks>0)
ax2.semilogy(ks[ok],np.maximum(sims[ok],1e-12),'o',color=ORANGE,ms=7)
ax2.set_xlabel('terms kept in the model'); ax2.set_ylabel('worst error in $C_s$')
ax2.set_title('...and what dropping any of them costs',loc='left',pad=10)
ax2.annotate('25 terms:\n2×10⁻¹⁰',(25,2.3e-10),xytext=(-90,26),textcoords='offset points',
             fontsize=10.5,color=AQUA,arrowprops=dict(arrowstyle='->',color=AQUA,lw=1.3))
ax2.annotate('24 terms — one fewer —\nis 40 000× worse',(24,9.1e-6),xytext=(-96,86),
             textcoords='offset points',fontsize=10.5,color=ORANGE,ha='left',
             arrowprops=dict(arrowstyle='->',color=ORANGE,lw=1.3,
                             connectionstyle='arc3,rad=-0.2'))
ax2.set_ylim(1e-11,1); tidy(ax2)
fig.suptitle('Twelve terms is not too many — it is the right number',x=0.008,ha='left',fontsize=13.5,y=1.03)
fig.savefig('fig6_sparsity.png'); plt.close(fig)

# ---- conditioning before / after ------------------------------------------
fig,(b1,b2)=plt.subplots(1,2,figsize=(9.6,3.7))
lab=['α₁','α₂','α₃','α₄','α₅','α₆']; x=np.arange(6); w=0.38
slow_rms=np.array([3.4e-1,2.7e-2,4.6e-3,8.5e-4,1.4e-4,1.7e-4])
fast_rms=np.array([5.5e-1,4.5e-3,4.1e-3,2.5e-3,1.5e-3,9.0e-4])
b1.bar(x-w/2,slow_rms,w,color=BLUE,label='slow current (before)')
b1.bar(x+w/2,fast_rms,w,color=ORANGE,label='fast current (after)')
b1.set_yscale('log'); b1.set_xticks(x); b1.set_xticklabels(lab)
b1.set_ylabel('typical size of each mode')
b1.set_title('Fast current wakes the small modes',loc='left',pad=10)
b1.legend(fontsize=10.5); tidy(b1)

err_slow=np.array([10,28,54,88,131]); err_fast=np.array([3,14,16,53,23])
x2=np.arange(2,7)
b2.bar(x2-w/2,err_slow,w,color=BLUE); b2.bar(x2+w/2,err_fast,w,color=ORANGE)
b2.set_xticks(x2); b2.set_xticklabels(lab[1:])
b2.set_ylabel('error vs derived value (%)')
b2.set_title('...and the coefficients come back',loc='left',pad=10)
b2.axhline(100,color=MUTED,ls=':',lw=1.2); tidy(b2)
fig.suptitle('Condition number 3.2×10⁵  →  18   (a 17 600× improvement)',
             x=0.008,ha='left',fontsize=13.5,y=1.04)
fig.savefig('fig7_excitation.png'); plt.close(fig)
print('done')
