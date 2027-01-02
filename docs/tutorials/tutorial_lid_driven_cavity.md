# Tutorial 4: Lid-Driven Cavity Flow (SIMPLE + Rhie–Chow)

This advanced tutorial walks through [`Examples/lid_driven_cavity.cpp`](https://github.com/behzaadh/CFVTool/blob/main/Examples/lid_driven_cavity.cpp) — an incompressible 2D Navier–Stokes solver built from CFVTool's operators and compared with the benchmark of **Ghia, Ghia & Shin (1982)**.

## Physical Problem

A square cavity of side $L = 0.1\text{ m}$ is filled with fluid of density $\rho = 1000\text{ kg/m}^3$ and viscosity $\mu = \rho L U_{\text{lid}} / \mathrm{Re}$.
- Three stationary walls (`Left`, `Right`, `Bottom`): no-slip $u = 0,\; v = 0$.
- Moving top lid (`Top`): $u = U_{\text{lid}} = 1.0\text{ m/s},\; v = 0$.
- Pressure: zero gradient on all walls, **pinned to $p = 0$ at one bottom face** (`N / 2`) so the pressure level is unique.

## The SIMPLE Loop in CFVTool

Inside the outer iteration loop of `lid_driven_cavity.cpp`, every textbook step from *Versteeg & Malalasekera Chapter 6* appears in just ~20 lines of C++:

```cpp
// 1. Solve under-relaxed u* and v* momentum equations using current pressure gradient
const CellVector gradP = gradientCellTerm(P);
const auto flow = solveMomentum(U_old, V_old, U_BC, V_BC, gradP,
                                viscosity, faceVelocity, rho, velocityRelax);

// 2. Interpolate cell velocities to faces using Rhie-Chow (avoids a checkerboard pressure)
faceVelocity = RhieChow(flow.U, flow.V, flow.U_aP, flow.V_aP, P,
                        createCellVariable(mesh, gradP.Xvalue),
                        createCellVariable(mesh, gradP.Yvalue));

// 3. Solve pressure-correction Poisson equation: div((V/aP) grad dP) = div(u_f)
FaceVariable mobility = volume / arithmeticMean(flow.U_aP);
mobility.Yvalue = (volume / arithmeticMean(flow.V_aP)).Yvalue;
const SpMat M    = diffusionTerm(velocityRelax * mobility) + std::get<0>(pressureBC);
const VectorXd b = divergenceTerm(faceVelocity) + std::get<1>(pressureBC);
const auto dP    = solvePDE(mesh, M, b);

// 4. Update pressure (with pressure under-relaxation) and correct cell velocities
P += pressureRelax * dP;
const CellVector gradDP = gradientCellTerm(dP);
U = correct(flow.U, gradDP.Xvalue, flow.U_aP, U_BC);
V = correct(flow.V, gradDP.Yvalue, flow.V_aP, V_BC);
```

## Comparison With Ghia, Ghia & Shin (1982)

Running `lid_driven_cavity 100` on a $51 \times 51$ mesh converges until $\max(|\Delta U|, |\Delta V|) < 10^{-7}$ and checks the RMS difference along both centerlines ($u(y)$ at $x = L/2$ and $v(x)$ at $y = L/2$) against all 17 published benchmark points from Ghia et al. (1982). Their values come from a simulation on a much finer grid, so this is a *verification* of the code, not a validation with measurements (see [Chapter 8](../theory/08_verification_and_grid_convergence.md)).

| $\mathrm{Re}$ | RMS difference in $u / U_{\text{lid}}$ | RMS difference in $v / U_{\text{lid}}$ |
|---|---|---|
| 100 | 0.008 | 0.005 |
| 400 | 0.041 | 0.053 |
| 1000 | 0.073 | 0.090 |

The agreement is good at $\mathrm{Re} = 100$. At higher Reynolds numbers, the numerical diffusion of the first-order upwind scheme makes the velocity peaks too small on this grid.

:::{figure} ../figures/fig_22_lid_driven_cavity_ghia.png
:name: fig-lid-cavity-ghia
:width: 100%

**Results of `Examples/lid_driven_cavity.cpp`** on $51 \times 51$ cells: (a) speed and streamlines at $\mathrm{Re} = 100$; (b) $u$ on the vertical centerline $x = L/2$; (c) $v$ on the horizontal centerline $y = L/2$. Lines are CFVTool results, markers are the values of Ghia, Ghia & Shin (1982).
:::

:::{tip}
**Student project: less numerical diffusion.** Run `./lid_driven_cavity 400` and `./lid_driven_cavity 1000` to repeat the table. Then refine the grid to $101 \times 101$ cells, or replace the upwind scheme in the momentum equations by a TVD scheme (`convectionTvdTerm`), and check how much the RMS differences decrease.
:::
