# SINDy and Galerkin reduced-order models for lithium diffusion in a battery particle

Course project for **CL 443, IIT Bombay** (supervisor: Prof. Jason Picardo), by Ishitva Yadav.

A lithium-ion cathode particle (NMC811) is modelled as a sphere in which lithium diffuses with a
concentration-dependent diffusivity. The full model is a nonlinear PDE solved on 1,000 radial nodes.
This project asks three questions:

1. How does the **shape, frequency and timing** of the applied current change the surface concentration?
2. Can a **2-ODE Galerkin model** replace the 1,000-node PDE, and where does it break?
3. Can **SINDy** (Sparse Identification of Nonlinear Dynamics) learn that reduced model from PDE data,
   and does it do better than Galerkin where Galerkin fails?

All final figures and numbers come from MATLAB.

![Galerkin vs PDE](matlab/FinalRedo/Results/exp4/fig6_galerkin_w3_w30.png)

## The model

Dimensionless Fick's law in a sphere:

```
dC/dtau = (1/r^2) d/dr [ r^2 f(C) dC/dr ]
f(C) dC/dr = -delta(tau)   at r = 1      (applied flux)
dC/dr      = 0             at r = 0      (symmetry)
C(r, 0)    = 1
```

Lithium balance: `dC_avg/dtau = -3 delta`.

The NMC811 diffusivity is a fitted Gompertz curve:
`f(C) = p4 + (p1 - p4) exp[-exp(-p2 (C - p3))]`, with p1 = 0.1008, p2 = -8.2105, p3 = 0.6986 and p4 = 0.0009.
Parameters: R = 2 um, c0 = 51554 mol/m^3, D0 = 2e-14 m^2/s.

**Galerkin model** (two shape functions, P1 = 1 and P2 = r^2 - 3/5):

```
dC_s/dtau = -35 f (C_s - C_avg) - 10 delta
```

## Experiments

| # | Question | Main result |
|---|---|---|
| 1 | Six flux shapes, same total lithium removed | Late (stepUp) flux gives a 14% lower minimum C_s than constant flux (0.1704 vs 0.1981) |
| 2 | Sine flux, omega = 2 to 80 | Higher frequency confines the disturbance to a thin surface layer |
| 3 | Constant f = 0.01 to 100 | Slow diffusion widens the surface-to-average gap |
| 4 | Galerkin vs PDE, omega = 0.5 to 200 | Within 0.12% up to omega = 5, about 21% error at omega = 200 |
| 5 | SINDy (STLSQ) on Lorenz, then on the PDE | Recovers Galerkin's coefficients at low omega; learns a better model at high omega |

### SINDy highlights

- **Choosing the sparsity threshold (lambda).** Four selection rules (R1 to R4) were benchmarked on the Lorenz
  system. With noisy, finite-difference derivatives, the error-based rules kept up to 56 terms, most of them
  spurious. The stability-filtered knee rule (R4) recovered exactly the 7 true terms with 0 spurious terms in every case.
  (`matlab/FinalRedo/Results/exp5_lorenz/table7_lorenz.csv`)
- **Learning from PDE data.** Library {C_s, C_avg, delta}, trained separately at omega = 0.1, 1, 10 and 100.
  - At omega = 1, SINDy finds (-35.04, 35.04, -10.00), the Galerkin coefficients.
  - At omega = 100 it finds (-133.2, 133.2, -17.6) and cuts the held-out multisine error from 11.5% (Galerkin) to 3.9%.
  (`table9_models.csv`, `table10_coefficients.csv`)
- **Generalisation.** In the cross-test (`table11_crosstest.csv`), each model is tested at every frequency.
  - A model trained at one frequency fails at the others.
  - The omega = 100 model has 1.4% error at omega = 100, against 16.3% for Galerkin, but 16% error at omega = 0.1.

## Repository layout

```
report/
  CL443_final_report.pdf        final report (10 pages)
  latex/                        LaTeX source + figures (compiles on Overleaf)
  slides/CL443_presentation.pdf
matlab/
  PDEPESolver.m, givePDEPESol.m, giveFforC.m, giveDeltafortau.m, giveC0forr.m
                                particle PDE solver (pdepe, 1000 nodes) and inputs
  runOneCase.m, runExp1to3.m    Experiments 1-3 (flux shape, frequency, diffusivity)
  makeExp23Figures.m, makeComparisonFigures.m, plotVs*.m   figures for Exps 1-3
  runGalerkinModel.m, runGalerkinCosTest.m, runReducedModel.m, runQuarticModel.m
                                earlier reduced-order model work
  stlsqSINDy.m, poolPolynomial.m, runLorenzSINDy.m, runSINDyCosTest.m, runExp6SINDy.m
                                earlier SINDy work
  Results/tables/master_results.csv   summary of every PDE run
  FinalRedo/                    clean MATLAB code behind report Sections 7-8
    run_all.m                   runs everything below
    exp4_galerkin.m             Galerkin vs PDE sweep   -> Results/exp4
    exp5_lorenz.m               lambda-rule benchmark   -> Results/exp5_lorenz
    exp5_pde.m                  SINDy on PDE data       -> Results/exp5_pde
    level3_battery.m            single-frequency SINDy walk-through
    stlsq10.m, ruleR4.m, libAndDeriv.m, poolPolyE.m, pdeRun.m, modelRun.m, ...
    Results/                    tables (.csv), numbers (.txt) and figures (.png)
prototypes/
  sindy_first_pass/             first SINDy experiments (MATLAB + Python cross-check)
  flux_study/                   early flux-shape study
```

## How to run

Requires MATLAB (tested on R2024+) with no extra toolboxes; `pdepe` and `ode45` are built in.

```matlab
% Experiments 1-3
cd matlab
runExp1to3

% Galerkin and SINDy (report Sections 7 and 8)
cd FinalRedo
run_all            % writes Results/exp4, Results/exp5_lorenz, Results/exp5_pde
```

Large `.mat` outputs are not tracked. Rerunning the scripts regenerates them.

## References

1. S. L. Brunton, J. L. Proctor, J. N. Kutz, "Discovering governing equations from data by sparse identification
   of nonlinear dynamical systems", *PNAS* 113 (15), 3932-3937, 2016. doi:10.1073/pnas.1517384113
2. Y. Sharma, MS thesis, IIT Bombay, 2025 (particle model and Galerkin derivation).
3. Ball et al., *J. Electrochem. Soc.* 171, 020552, 2024. doi:10.1149/1945-7111/ad2953 (NMC811 diffusivity fit).
