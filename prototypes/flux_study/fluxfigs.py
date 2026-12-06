import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from fluxstudy import *

BLUE,ORANGE,AQUA,YEL,MAG,GRN='#2a78d6','#eb6834','#1baf7a','#eda100','#e87ba4','#008300'
COL=[BLUE,ORANGE,AQUA,YEL,MAG,GRN]
INK,MUTED,GRID='#15181E','#52514E','#D9D8D4'
plt.rcParams.update({'figure.facecolor':'white','axes.facecolor':'white','font.size':11,
 'axes.edgecolor':GRID,'axes.labelcolor':INK,'text.color':INK,'xtick.color':MUTED,
 'ytick.color':MUTED,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':190,
 'savefig.bbox':'tight','lines.linewidth':1.9,'legend.frameon':False,'axes.titlesize':12})
def tidy(a): a.grid(True,axis='y',alpha=.5,color=GRID); a.set_axisbelow(True)

R={}
for name,fx in PROFILES:
    t,C,Cs,Cavg,rc,V=solve(fx)
    R[name]=(t,np.array([fx(x) for x in t]),Cs,Cavg)

# ---- FIG 1: the three primary signals -------------------------------------
fig,ax=plt.subplots(3,1,figsize=(8.4,7.4),sharex=True)
for (name,_),c in zip(PROFILES,COL):
    t,d,Cs,Cavg=R[name]
    ax[0].plot(t,d,color=c,label=name); ax[1].plot(t,Cs,color=c); ax[2].plot(t,Cavg,color=c)
ax[0].set_ylabel('applied flux  δ');   ax[0].set_title('Input',loc='left',pad=8)
ax[1].set_ylabel('surface  $C_s$');    ax[1].set_title('Surface concentration — the safety-critical output',loc='left',pad=8)
ax[2].set_ylabel('average  $C_{avg}$');ax[2].set_title('Average concentration — the state of charge',loc='left',pad=8)
ax[2].set_xlabel('dimensionless time  τ')
for a in ax: tidy(a)
ax[0].legend(ncol=3,fontsize=10,loc='upper right')
ax[2].text(0.02,0.10,'all six curves end at the same value:\nevery profile removes the same total lithium',
           transform=ax[2].transAxes,fontsize=10,color=MUTED)
fig.savefig('f1_signals.png'); plt.close(fig)

# ---- FIG 2: the gap, and the headline safety result ------------------------
fig,(a1,a2)=plt.subplots(1,2,figsize=(10.2,3.9),gridspec_kw={'width_ratios':[1.6,1]})
for (name,_),c in zip(PROFILES,COL):
    t,d,Cs,Cavg=R[name]; a1.plot(t,Cavg-Cs,color=c,label=name)
a1.set_xlabel('dimensionless time  τ'); a1.set_ylabel('$C_{avg} - C_s$')
a1.set_title('Diffusion lag: how far the surface falls behind the bulk',loc='left',pad=8)
a1.legend(ncol=2,fontsize=9.5); tidy(a1)
names=[n for n,_ in PROFILES]; mins=[R[n][2].min() for n in names]
o=np.argsort(mins)
a2.barh([names[i] for i in o],[mins[i] for i in o],color=[COL[i] for i in o],height=.62)
a2.invert_yaxis(); a2.set_xlabel('minimum surface concentration reached')
a2.set_title('Same charge removed, very different minimum',loc='left',pad=8)
a2.grid(True,axis='x',alpha=.5,color=GRID); a2.set_axisbelow(True)
for i,k in enumerate(o): a2.text(mins[k]+0.004,i,f'{mins[k]:.3f}',va='center',fontsize=10,color=INK)
a2.set_xlim(0,0.32)
fig.suptitle('Every profile removes identical total lithium (ΔC$_{avg}$ = 0.600)',
             x=0.008,ha='left',fontsize=12.5,y=1.04)
fig.savefig('f2_gap.png'); plt.close(fig)

# ---- FIG 3: the quasi-steady law ------------------------------------------
fig,ax=plt.subplots(figsize=(6.4,5.2))
for (name,_),c in zip(PROFILES,COL):
    t,d,Cs,Cavg=R[name]; m=t>0.6
    ax.plot(d[m]/(5*0.10),(Cavg-Cs)[m],'.',color=c,ms=3.0,label=name,alpha=.75)
lim=[0,0.23]; ax.plot(lim,lim,color=INK,lw=1.4,ls='--')
ax.text(0.145,0.128,'1 : 1',rotation=41,fontsize=11,color=INK)
ax.set_xlim(lim); ax.set_ylim(0,0.23)
ax.set_xlabel('quasi-steady prediction   δ / 5f'); ax.set_ylabel('measured  $C_{avg} - C_s$')
ax.set_title('A simple algebraic law, and where it breaks',loc='left',pad=10)
ax.legend(fontsize=9.5,markerscale=3,loc='upper left'); tidy(ax)
ax.text(0.98,0.04,'constant flux: within 1.1 %\nfast-changing flux: departs by ~19 %',
        transform=ax.transAxes,ha='right',fontsize=10,color=MUTED)
fig.savefig('f3_law.png'); plt.close(fig)

# ---- FIG 4: frequency response --------------------------------------------
ws=np.array([0.25,0.5,1,2,4,8,16,32,64]); amp=[];ph=[]
for w in ws:
    fx=lambda t,w=w: D0*(1+np.sin(w*t))
    tm=max(8.0,10*2*np.pi/w) if w<2 else 8.0
    t,C,Cs,Cavg,rc,V=solve(fx,tmax=tm,nt=5000)
    g=Cavg-Cs; d=np.array([fx(x) for x in t]); m=t>t.max()*0.5
    tt=t[m]; A=np.column_stack([np.sin(w*tt),np.cos(w*tt)])
    cg=np.linalg.lstsq(A,g[m]-g[m].mean(),rcond=None)[0]
    cd=np.linalg.lstsq(A,d[m]-d[m].mean(),rcond=None)[0]
    amp.append(np.hypot(*cg))
    p=np.degrees(np.arctan2(cg[1],cg[0])-np.arctan2(cd[1],cd[0])); ph.append((p+180)%360-180)
amp=np.array(amp); ph=np.array(ph); qs=D0/(5*0.10)
fig,(b1,b2)=plt.subplots(1,2,figsize=(10.2,4.0))
b1.loglog(ws,amp,'o-',color=BLUE,ms=6)
b1.axhline(qs,color=MUTED,ls=':',lw=1.4)
wf=np.logspace(np.log10(3),np.log10(90),50); b1.loglog(wf,D0/np.sqrt(0.10*wf),color=ORANGE,ls='--',lw=1.6)
b1.text(0.3,0.104,'quasi-steady limit  δ₁/5f',fontsize=10,color=MUTED)
b1.text(24,0.062,'high-frequency limit\nδ₁/√(f ω)',fontsize=10,color=ORANGE,ha='center')
b1.axvline(2.5,color=GRN,lw=1.2,ls='-.'); b1.text(2.75,0.021,'ω* = 25f',fontsize=10,color=GRN)
b1.set_xlabel('forcing frequency  ω'); b1.set_ylabel('amplitude of  $C_{avg}-C_s$')
b1.set_title('Amplitude falls once forcing outruns diffusion',loc='left',pad=9)
b1.grid(True,which='both',alpha=.4,color=GRID); b1.set_axisbelow(True)
b2.semilogx(ws,ph,'o-',color=BLUE,ms=6)
b2.axhline(-45,color=ORANGE,ls='--',lw=1.6); b2.text(0.3,-42.5,'−45°  semi-infinite (Warburg) limit',fontsize=10,color=ORANGE)
b2.axhline(0,color=MUTED,ls=':',lw=1.2)
b2.set_xlabel('forcing frequency  ω'); b2.set_ylabel('phase lag behind δ  (degrees)')
b2.set_title('...and lags, saturating at −45°',loc='left',pad=9)
b2.set_ylim(-50,5); b2.grid(True,which='both',alpha=.4,color=GRID); b2.set_axisbelow(True)
fig.suptitle('Frequency response of the diffusion lag',x=0.008,ha='left',fontsize=12.5,y=1.03)
fig.savefig('f4_frequency.png'); plt.close(fig)
np.savetxt('frequency_response.csv',np.column_stack([ws,amp,amp/qs,ph]),delimiter=',',
           header='omega,gap_amplitude,attenuation,phase_lag_deg',comments='')

# ---- FIG 5: constant f versus the real NMC811 f(C) ------------------------
fig,(c1,c2)=plt.subplots(1,2,figsize=(10.2,3.9))
Cg=np.linspace(0,1,300)
c1.semilogy(Cg,F_CONST(Cg),color=BLUE,label='constant  f = 0.10')
c1.semilogy(Cg,f_nmc(Cg),color=ORANGE,label='NMC811  f(C)')
c1.set_xlabel('concentration  C'); c1.set_ylabel('f(C)')
c1.set_title('The two diffusivity models',loc='left',pad=9); c1.legend(fontsize=10); tidy(c1)
for lab,fC,c in [('constant  f = 0.10',F_CONST,BLUE),('NMC811  f(C)',f_nmc,ORANGE)]:
    t,C,Cs,Cavg,rc,V=solve(flux_constant,fC=fC,tmax=4.0)
    c2.plot(Cavg,Cavg-Cs,color=c,label=lab)
    c2.plot(Cavg[0],(Cavg-Cs)[0],'o',color=c,ms=6)
c2.invert_xaxis()
c2.set_xlabel('state of charge  $C_{avg}$   (discharge →)'); c2.set_ylabel('$C_{avg} - C_s$')
c2.set_title('Same current: the lag is worst when the particle is full',loc='left',pad=9)
c2.legend(fontsize=10); tidy(c2)
c2.text(0.97,0.90,'2.1× larger lag at high state of charge',transform=c2.transAxes,
        ha='right',fontsize=10,color=ORANGE)
fig.savefig('f5_diffusivity.png'); plt.close(fig)

# ---- FIG 6: hysteresis loops ----------------------------------------------
fig,ax=plt.subplots(figsize=(6.0,5.0))
for w,c in zip([1,4,16,64],[BLUE,ORANGE,AQUA,MAG]):
    fx=lambda t,w=w: D0*(1+np.sin(w*t))
    tm=max(8.0,6*2*np.pi/w) if w<2 else 8.0
    t,C,Cs,Cavg,rc,V=solve(fx,tmax=tm,nt=5000)
    m=t>t.max()*0.6
    ax.plot(Cavg[m],Cs[m],color=c,lw=1.7,label=f'ω = {w}')
ax.set_xlabel('average concentration  $C_{avg}$'); ax.set_ylabel('surface concentration  $C_s$')
ax.set_title('Surface against bulk, over one forcing cycle',loc='left',pad=10)
ax.legend(fontsize=10); tidy(ax)
ax.text(0.03,0.06,'A wider loop means a larger lag.\nSlow forcing collapses the loop onto a line.',
        transform=ax.transAxes,fontsize=10,color=MUTED)
fig.savefig('f6_hysteresis.png'); plt.close(fig)
print('figures written')
