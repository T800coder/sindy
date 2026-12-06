"""
make_figures.py  -  produces the four slides' worth of figures, plus results.txt

    python3 make_figures.py

Writes into the folder it is run from:
    fig1_flux.png            the current pattern that was applied
    fig2_modes.png           the three mixing amounts over time
    fig3_reconstruction.png  discovered model vs truth
    fig4_coefficients.png    found coefficient beside derived coefficient
    fig5_conditioning.png    why the higher modes fail
    results.txt              everything the script printed
"""
import sys, itertools
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
import sindy_battery as sb          # reuse the verified pipeline

# ---- plotting style: one system, readable when projected --------------------
BLUE, ORANGE, AQUA = '#2a78d6', '#eb6834', '#1baf7a'
INK, MUTED, GRID = '#0b0b0b', '#52514e', '#d9d8d4'
plt.rcParams.update({
    'figure.facecolor':'#fcfcfb', 'axes.facecolor':'#fcfcfb',
    'font.size':12, 'axes.labelsize':12, 'axes.titlesize':13,
    'axes.edgecolor':GRID, 'axes.linewidth':1.0, 'axes.labelcolor':INK,
    'text.color':INK, 'xtick.color':MUTED, 'ytick.color':MUTED,
    'xtick.labelsize':11, 'ytick.labelsize':11,
    'grid.color':GRID, 'grid.linewidth':0.8, 'legend.frameon':False,
    'axes.spines.top':False, 'axes.spines.right':False,
    'figure.dpi':160, 'savefig.bbox':'tight', 'lines.linewidth':2.0,
})
def tidy(ax):
    ax.grid(True, axis='y', alpha=0.55); ax.set_axisbelow(True)

# ============================================================================
# Reproduce Experiment 1: data from thesis Eq. 38, recovered by SINDy
# ============================================================================
flux = lambda t: 0.035*(np.sin(1.9*t)+0.7*np.sin(5.3*t+1.1)
                       +0.5*np.sin(0.8*t+2.4)+0.4*np.sin(11.0*t))
t = np.linspace(0, 25, 6000)
sol = solve_ivp(sb.eq38_rhs, (0, 25), [0.5, 0, 0], t_eval=t, args=(flux,),
                rtol=1e-12, atol=1e-14)
A = sol.y.T
d = flux(t)
dA = np.array([sb.eq38_rhs(tt, aa, flux) for tt, aa in zip(t, A)])
Theta, names = sb.library(A, d, 3)
Xi = np.column_stack([sb.stlsq(Theta, dA[:, i], 0.02) for i in range(3)])

# ---- FIG 1 : the applied current ------------------------------------------
fig, ax = plt.subplots(figsize=(8, 2.9))
ax.plot(t, d, color=BLUE)
ax.axhline(0, color=GRID, lw=1)
ax.set_xlabel('dimensionless time  τ'); ax.set_ylabel('surface flux  δ')
ax.set_title('The current pattern applied to the particle', loc='left', pad=12)
ax.text(0.99, 0.95, 'rich and varied — a constant current\nteaches the method almost nothing',
        transform=ax.transAxes, ha='right', va='top', fontsize=10, color=MUTED)
tidy(ax); fig.savefig('fig1_flux.png'); plt.close(fig)

# ---- FIG 2 : the three mixing amounts -------------------------------------
fig, ax = plt.subplots(figsize=(8, 3.6))
ends = [(A[-1, k], c, lab) for k, (c, lab) in
        enumerate(zip([BLUE, ORANGE, AQUA], ['\u03b1\u2081', '\u03b1\u2082', '\u03b1\u2083']))]
for k, (c, lab) in enumerate(zip([BLUE, ORANGE, AQUA], ['\u03b1\u2081', '\u03b1\u2082', '\u03b1\u2083'])):
    ax.plot(t, A[:, k], color=c, label=lab)
# direct labels, nudged apart so they never overlap
order = np.argsort([e[0] for e in ends])
offsets = {}
prev = -1e9
for j in order:
    y = max(ends[j][0], prev + 0.055)
    offsets[j] = y
    prev = y
for j, (yv, c, lab) in enumerate(ends):
    ax.annotate(lab, (t[-1], offsets[j]), xytext=(8, 0), textcoords='offset points',
                color=c, fontsize=13, va='center', fontweight='bold',
                annotation_clip=False)
ax.axhline(0, color=GRID, lw=1)
ax.set_xlabel('dimensionless time  \u03c4'); ax.set_ylabel('mixing amount')
ax.set_title('The three numbers that replace a thousand', loc='left', pad=12)
ax.set_xlim(0, 25.6); tidy(ax)
fig.text(0.02, -0.06,
         '\u03b1\u2081 is the average concentration inside the particle, so it is also the state of charge. '
         '\u03b1\u2082 and \u03b1\u2083\ndescribe how the profile bends away from flat. '
         'Together these three reconstruct the whole field.',
         fontsize=10, color=MUTED, va='top')
fig.savefig('fig2_modes.png'); plt.close(fig)

# ---- FIG 3 : does the discovered model reproduce the truth? ---------------
def discovered_rhs(tt, a):
    row = sb.library(np.array([a]), np.array([flux(tt)]), 3)[0][0]
    return row @ Xi
sd = solve_ivp(discovered_rhs, (0, 25), [0.5, 0, 0], t_eval=t, rtol=1e-10, atol=1e-12)
Ad = sd.y.T
P1v = np.array([1.0, -2/3, 8/15])            # P_i(1): surface values
Cs_true, Cs_disc = A @ P1v, Ad @ P1v

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 5.0), sharex=True,
                               gridspec_kw={'height_ratios':[3, 1]})
ax1.plot(t, Cs_true, color=BLUE, label='thesis Eq. 38 (truth)')
ax1.plot(t, Cs_disc, color=ORANGE, ls='--', label='equation SINDy discovered')
ax1.set_ylabel('surface concentration  $C_s$')
ax1.set_title('The discovered equation, integrated forward, reproduces the truth',
              loc='left', pad=12)
ax1.legend(loc='upper right'); tidy(ax1)
ax2.plot(t, np.abs(Cs_disc - Cs_true), color=MUTED)
ax2.set_yscale('log'); ax2.set_ylabel('|error|'); ax2.set_xlabel('dimensionless time  τ')
tidy(ax2)
fig.savefig('fig3_reconstruction.png'); plt.close(fig)

# ---- FIG 4 : found coefficient beside derived coefficient -----------------
true2 = sb.EQ38[1]
terms = [k for k in names if k in true2]
found = np.array([Xi[names.index(k), 1] for k in terms])
truth = np.array([true2[k] for k in terms])
x = np.arange(len(terms)); w = 0.38
fig, ax = plt.subplots(figsize=(9, 4.0))
ax.bar(x - w/2, truth, w, color=BLUE,   label='derived by hand (thesis Eq. 38)')
ax.bar(x + w/2, found, w, color=ORANGE, label='discovered by SINDy')
ax.axhline(0, color=INK, lw=1)
ax.set_xticks(x); ax.set_xticklabels([k.replace('*', '·') for k in terms],
                                     rotation=45, ha='right', fontsize=10)
ax.set_ylabel('coefficient in  dα₂/dτ')
ax.set_title('All twelve coefficients recovered — bars are indistinguishable', loc='left', pad=12)
ax.legend(loc='upper left'); tidy(ax)
worst = np.max(np.abs(found - truth) / np.abs(truth)) * 100
ax.text(0.99, 0.05, f'largest disagreement: {worst:.4f}%\n'
                    f'library had {len(names)} candidate terms; {int((Xi[:,1]!=0).sum())} survived',
        transform=ax.transAxes, ha='right', fontsize=10, color=MUTED)
fig.savefig('fig4_coefficients.png'); plt.close(fig)

# ============================================================================
# Experiment 2: the same question, asked of full-PDE data
# ============================================================================
NM = 6
_, eta, K, Psurf, Pfun = sb.galerkin_constants(NM)
flux2 = lambda tt: 0.09*(np.sin(1.3*tt)+0.8*np.sin(4.7*tt+1.0)
                         +0.7*np.sin(12*tt+0.3)+0.6*np.sin(29*tt+2.0))
t2, C2, dC2, rc, V = sb.solve_pde(lambda c: np.ones_like(c), flux2)
A2 = sb.project(C2, rc, V, eta, Pfun)
dA2 = sb.project(dC2, rc, V, eta, Pfun)
d2 = flux2(t2)
m = slice(60, None)
Th2 = np.column_stack([A2[m], d2[m]])
Xi2 = np.column_stack([sb.stlsq(Th2, dA2[m, i], 0.05) for i in range(3)])
tr2 = np.array([-K[1][j]/eta[1] for j in range(NM)] + [-3*Psurf[1]/eta[1]])
err = np.abs(Xi2[:, 1] - tr2) / np.abs(np.where(tr2 == 0, np.nan, tr2)) * 100
rms = np.sqrt((A2**2).mean(axis=0))

# ---- FIG 5 : why the higher modes fail ------------------------------------
fig, (axA, axB) = plt.subplots(1, 2, figsize=(9.5, 3.6))
axA.bar(np.arange(1, NM+1), rms, color=BLUE, width=0.6)
axA.set_yscale('log'); axA.set_xlabel('mode number'); axA.set_ylabel('typical size of αᵢ')
axA.set_title('Each mode is ~10× smaller than the last', loc='left', pad=10)
tidy(axA)
idx = np.arange(2, NM+1)
axB.bar(idx, err[1:NM], color=ORANGE, width=0.6)
axB.set_xlabel('coefficient on mode number'); axB.set_ylabel('error vs derived value (%)')
axB.set_title('...and the error grows in exactly that order', loc='left', pad=10)
axB.axhline(100, color=MUTED, lw=1, ls=':')
tidy(axB)
fig.suptitle('The failure is ill-conditioning, not a broken method', x=0.008, ha='left',
             fontsize=13, y=1.04)
fig.savefig('fig5_conditioning.png'); plt.close(fig)

print('figures written:')
for f in ['fig1_flux.png','fig2_modes.png','fig3_reconstruction.png',
          'fig4_coefficients.png','fig5_conditioning.png']:
    print('   ', f)
print(f'\nExperiment 1 surface concentration stayed in [{Cs_true.min():.3f}, {Cs_true.max():.3f}]')
print(f'Experiment 1 largest coefficient disagreement: {worst:.4f}%')
print(f'Experiment 2 error by mode: ' +
      '  '.join(f'a{j+1}={err[j]:.0f}%' for j in range(1, NM)))
print(f'Experiment 2 library condition number: '
      f'{np.linalg.cond(Th2/np.linalg.norm(Th2,axis=0)):.1e}')
