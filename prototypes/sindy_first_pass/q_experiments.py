"""Answers two of the questions numerically:
   (1) can the 12-term model be made smaller, and what does it cost?
   (2) would a different sparse-regression algorithm fix the ill-conditioned PDE case?"""
import numpy as np, itertools
from scipy.integrate import solve_ivp
import sindy_battery as sb

# ---------------- data from thesis Eq. 38 (the case with a known answer) -----
flux = lambda t: 0.035*(np.sin(1.9*t)+0.7*np.sin(5.3*t+1.1)
                        +0.5*np.sin(0.8*t+2.4)+0.4*np.sin(11.0*t))
t = np.linspace(0, 25, 6000)
sol = solve_ivp(sb.eq38_rhs, (0,25), [0.5,0,0], t_eval=t, args=(flux,), rtol=1e-12, atol=1e-14)
A, d = sol.y.T, flux(t)
dA = np.array([sb.eq38_rhs(tt,aa,flux) for tt,aa in zip(t,A)])
Th, names = sb.library(A, d, 3)
P1v = np.array([1.0, -2/3, 8/15])

# split: fit on the first 70% of the record, test on the last 30%
ntr = int(0.7*len(t)); tr, te = slice(0,ntr), slice(ntr,None)

def fit(lam):
    return np.column_stack([sb.stlsq(Th[tr], dA[tr,i], lam) for i in range(3)])

print("="*88)
print("Q4  — sweep the pruning threshold lambda: how few terms can the model have?")
print("="*88)
print(f"{'lambda':>8} {'terms':>6} {'held-out RMS err':>18} {'AIC':>12} {'sim err in Cs':>15}  verdict")
n = len(t[te])
rows=[]
for lam in [0.0005,0.002,0.005,0.01,0.02,0.05,0.1,0.2,0.35,0.5,0.8,1.2,2.0,3.5,6.0,10.0]:
    Xi = fit(lam)
    k = int(np.count_nonzero(Xi))
    pred = Th[te] @ Xi
    rss  = float(((pred - dA[te])**2).sum())
    rms  = np.sqrt(rss/(n*3))
    aic  = n*3*np.log(max(rss,1e-300)/(n*3)) + 2*k
    # integrate the pruned model forward and compare surface concentration
    def rhs(tt, a):
        row = sb.library(np.array([a]), np.array([flux(tt)]), 3)[0][0]
        return row @ Xi
    try:
        sd = solve_ivp(rhs, (0,25), [0.5,0,0], t_eval=t, rtol=1e-9, atol=1e-11)
        simerr = float(np.abs(sd.y.T@P1v - A@P1v).max()) if sd.y.shape[1]==len(t) else np.nan
    except Exception:
        simerr = np.nan
    rows.append((lam,k,rms,aic,simerr))
    tag = ''
    if k == 25: tag = '  <-- the true model (25 terms across 3 eqns)'
    print(f"{lam:8.4f} {k:6d} {rms:18.3e} {aic:12.1f} {simerr:15.3e}{tag}")

best = min(rows, key=lambda r: r[3])
print(f"\nAIC picks lambda = {best[0]}  ->  {best[1]} terms."
      "  AIC is the formal version of 'as simple as possible, but not simpler'.")

# ---------------- Q3/Q4: does ridge help the ill-conditioned PDE case? -------
print("\n" + "="*88)
print("Q3  — STLSQ vs sequentially-thresholded RIDGE on the ill-conditioned PDE data")
print("="*88)
NM = 6
_, eta, K, Psurf, Pfun = sb.galerkin_constants(NM)
flux2 = lambda tt: 0.09*(np.sin(1.3*tt)+0.8*np.sin(4.7*tt+1.0)
                         +0.7*np.sin(12*tt+0.3)+0.6*np.sin(29*tt+2.0))
t2, C2, dC2, rc, V = sb.solve_pde(lambda c: np.ones_like(c), flux2)
A2  = sb.project(C2,  rc, V, eta, Pfun)
dA2 = sb.project(dC2, rc, V, eta, Pfun)
d2  = flux2(t2); m = slice(60, None)
Th2 = np.column_stack([A2[m], d2[m]])
nm2 = [f'a{j+1}' for j in range(NM)] + ['delta']

def stridge(Theta, y, lam, alpha, it=40):
    s = np.linalg.norm(Theta, axis=0); s[s==0]=1
    Tn = Theta/s
    def ridge(X, y):
        return np.linalg.solve(X.T@X + alpha*np.eye(X.shape[1]), X.T@y)
    Xi = ridge(Tn, y)
    for _ in range(it):
        sm = np.abs(Xi/s) < lam; Xi[sm]=0; bg=~sm
        if not bg.any(): break
        Xi[bg] = ridge(Tn[:,bg], y)
    return Xi/s

for i in (1,2):
    true = np.array([-K[i][j]/eta[i] for j in range(NM)] + [-3*Psurf[i]/eta[i]])
    print(f"\n  dalpha{i+1}/dtau        " + " ".join(f"{n:>9}" for n in nm2))
    print(f"    derived           " + " ".join(f"{v:9.2f}" for v in true))
    x0 = sb.stlsq(Th2, dA2[m,i], 0.05)
    e0 = np.abs(x0-true)/np.abs(np.where(true==0,np.nan,true))*100
    print(f"    STLSQ             " + " ".join(f"{v:9.2f}" for v in x0))
    print(f"      error %         " + " ".join(f"{v:8.0f}%" for v in e0))
    for alpha in (1e-4, 1e-2, 1e-1):
        xr = stridge(Th2, dA2[m,i], 0.05, alpha)
        er = np.abs(xr-true)/np.abs(np.where(true==0,np.nan,true))*100
        print(f"    ridge a={alpha:<6g}    " + " ".join(f"{v:9.2f}" for v in xr))
        print(f"      error %         " + " ".join(f"{v:8.0f}%" for v in er))
