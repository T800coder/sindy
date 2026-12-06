import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import diags

F_CONST = lambda C: np.full_like(C, 0.10)
def f_nmc(C):
    a,b,c,d = 0.1008, -8.2105, 0.6986, 0.0009
    return d + (a-d)*np.exp(-np.exp(-b*(np.clip(C,0,1)-c)))

def solve(flux, fC=F_CONST, M=400, tmax=4.0, nt=1600, C0=0.90):
    rf=np.linspace(0,1,M+1); rc=0.5*(rf[:-1]+rf[1:]); dr=rf[1]-rf[0]
    V=(rf[1:]**3-rf[:-1]**3)/3.0
    def rhs(t,C):
        Cf=0.5*(C[:-1]+C[1:]); F=np.zeros(M+1)
        F[1:-1]=rf[1:-1]**2*fC(Cf)*(C[1:]-C[:-1])/dr
        F[-1]=-flux(t)
        return (F[1:]-F[:-1])/V
    J=diags([np.ones(M-1),np.ones(M),np.ones(M-1)],[-1,0,1])
    te=np.linspace(0,tmax,nt)
    s=solve_ivp(rhs,(0,tmax),np.full(M,C0),t_eval=te,method='BDF',
                rtol=1e-9,atol=1e-11,jac_sparsity=J)
    C=s.y.T
    Cavg=C@(3*V)
    Cs=C[:,-1]+(C[:,-1]-C[:,-2])*((1-rc[-1])/(rc[-1]-rc[-2]))
    return s.t,C,Cs,Cavg,rc,V

D0=0.05; TM=4.0
def flux_constant(t):  return D0
def flux_step(t):      return 2*D0 if (TM/4 <= t < 3*TM/4) else 0.0
def flux_rampup(t):    return 2*D0*(t/TM)
def flux_rampdown(t):  return 2*D0*(1-t/TM)
def flux_sin(t):       return D0*(1+np.sin(2*np.pi*t/TM*2))
def flux_cos(t):       return D0*(1-np.cos(2*np.pi*t/TM*2))
PROFILES=[('constant',flux_constant),('step',flux_step),('ramp up',flux_rampup),
          ('ramp down',flux_rampdown),('sinusoidal',flux_sin),('cosine',flux_cos)]

if __name__=='__main__':
    print(f"{'profile':12} {'Cs_min':>8} {'Cavg_end':>9} {'max gap':>8} {'total charge':>13}")
    for name,fx in PROFILES:
        t,C,Cs,Cavg,rc,V=solve(fx)
        d=np.array([fx(tt) for tt in t])
        q=np.trapezoid(3*d,t)
        print(f"{name:12} {Cs.min():8.4f} {Cavg[-1]:9.4f} {(Cavg-Cs).max():8.4f} {q:13.4f}")
        assert abs((Cavg[0]-Cavg[-1])-q) < 3e-3, "mass not conserved"
    print("\nmass conservation verified for every profile")
