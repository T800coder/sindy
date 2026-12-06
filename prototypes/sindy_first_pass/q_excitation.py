"""Does faster excitation actually fix the ill-conditioning? The decisive test."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import diags
import sindy_battery as sb

NM=6
_, eta, K, Psurf, Pfun = sb.galerkin_constants(NM)
TRUE = {i: np.array([-K[i][j]/eta[i] for j in range(NM)] + [-3*Psurf[i]/eta[i]]) for i in (1,2)}

def solve(flux, M, tmax, nt, C0=0.55):
    rf=np.linspace(0,1,M+1); rc=0.5*(rf[:-1]+rf[1:]); dr=rf[1]-rf[0]
    V=(rf[1:]**3-rf[:-1]**3)/3.0
    def rhs(t,C):
        F=np.zeros(M+1)
        F[1:-1]=rf[1:-1]**2*(C[1:]-C[:-1])/dr
        F[-1]=-flux(t)
        return (F[1:]-F[:-1])/V
    te=np.linspace(0,tmax,nt)
    J=diags([np.ones(M-1),np.ones(M),np.ones(M-1)],[-1,0,1])  # tridiagonal: huge speedup
    s=solve_ivp(rhs,(0,tmax),np.full(M,C0),t_eval=te,method='BDF',rtol=1e-10,atol=1e-12,jac_sparsity=J)
    dC=np.array([rhs(a,b) for a,b in zip(s.t,s.y.T)])
    return s.t, s.y.T, dC, rc, V

def run(flux, M, tmax, nt, label):
    t,C,dC,rc,V = solve(flux,M,tmax,nt)
    A  = sb.project(C,  rc,V,eta,Pfun)
    dA = sb.project(dC, rc,V,eta,Pfun)
    d  = flux(t); m=slice(40,None)
    Th = np.column_stack([A[m], d[m]])
    cond = np.linalg.cond(Th/np.linalg.norm(Th,axis=0))
    rms  = np.sqrt((A**2).mean(axis=0))
    print(f"\n{label}")
    print(f"   C stayed in [{C.min():.3f},{C.max():.3f}]   condition number = {cond:.2e}")
    print(f"   mode sizes: " + "  ".join(f"a{j+1}={rms[j]:.1e}" for j in range(NM)))
    print(f"   ratio a1/a6 = {rms[0]/rms[5]:.0f}x")
    for i in (1,2):
        Xi = sb.stlsq(Th, dA[m,i], 0.05)
        e  = np.abs(Xi-TRUE[i])/np.abs(np.where(TRUE[i]==0,np.nan,TRUE[i]))*100
        print(f"   dalpha{i+1}  error %: " + "  ".join(
            f"a{j+1}={e[j]:.0f}%" for j in range(1,NM)) + f"   delta={e[6]:.0f}%")
    return cond

slow = lambda t: 0.09*(np.sin(1.3*t)+0.8*np.sin(4.7*t+1.0)+0.7*np.sin(12*t+.3)+0.6*np.sin(29*t+2.))
fast = lambda t: 0.05*(np.sin(60*t)+np.sin(150*t+1.)+np.sin(340*t+.3)+np.sin(700*t+2.)+np.sin(1400*t+.7))

print("="*84); print("Does faster current variation fix the conditioning?"); print("="*84)
c1 = run(slow, 600, 12.0, 4000, "A) the excitation used so far — mostly slow")
c2 = run(fast, 1600, 1.2, 5000, "B) broadband, ~50x faster — the physically motivated fix")
print(f"\nCondition number improved by a factor of {c1/c2:.0f}x")
