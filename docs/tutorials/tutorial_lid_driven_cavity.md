# Tutorial 4: Lid-Driven Cavity Flow (SIMPLE + Rhie–Chow)

This advanced tutorial walks through [`Examples/lid_driven_cavity.cpp`](https://github.com/behzaadh/CFVTool/blob/main/Examples/lid_driven_cavity.cpp) — a complete incompressible 2D Navier–Stokes solver built cleanly out of CFVTool's modular operators and validated against the famous **Ghia, Ghia & Shin (1982)** benchmark!

## Physical Problem

A square cavity of side $L = 0.1\text{ m}$ is filled with fluid of density $\rho = 1000\text{ kg/m}^3$ and viscosity $\mu = \rho L U_{\text{lid}} / \mathrm{Re}$.
- Three stationary walls (`Left`, `Right`, `Bottom`): no-slip $u = 0,\; v = 0$.
- Moving top lid (`Top`): $u = U_{\text{lid}} = 1.0\text{ m/s},\; v = 0$.
- Pressure: zero gradient on all walls, **pinned to $p = 0$ at one bottom face** (`N / 2`) so the pressure level is unique!

## The SIMPLE Loop in CFVTool

Inside the outer iteration loop of `lid_driven_cavity.cpp`, every textbook step from *Versteeg & Malalasekera Chapter 6* appears in just ~20 lines of C++:

```cpp
// 1. Solve under-relaxed u* and v* momentum equations using current pressure gradient
const CellVector gradP = gradientCellTerm(P);
const auto flow = solveMomentum(U_old, V_old, U_BC, V_BC, gradP,
                                viscosity, faceVelocity, rho, velocityRelax);

// 2. Interpolate cell velocities to faces using Rhie-Chow (kills checkerboard pressure!)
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

## Validation Against Ghia, Ghia & Shin (1982)

Running `lid_driven_cavity 100` on a $51 \times 51$ mesh converges until $\max(|\Delta U|, |\Delta V|) < 10^{-7}$ and checks the RMS difference along both centerlines ($u(y)$ at $x = L/2$ and $v(x)$ at $y = L/2$) against all 17 published benchmark points from Ghia et al. (1982):

:::{figure} ../figures/fig_22_lid_driven_cavity_ghia.png
:name: fig-lid-cavity-ghia
:width: 100%

**Lid-driven cavity benchmark validation (`Examples/lid_driven_cavity.cpp`):** (a) Velocity magnitude contours and recirculation vortex streamlines at $\mathrm{Re} = 100$; (b) Vertical centerline horizontal velocity $u(y)$ at $x = L/2$; (c) Horizontal centerline vertical velocity $v(x)$ at $y = L/2$ comparing FVM against Ghia, Ghia & Shin (1982) across $\mathrm{Re} = 100, 400, 1000$.
:::

:::{tip}
**Try running higher Reynolds numbers!**
Run `./lid_driven_cavity 400` and `./lid_driven_cavity 1000` and compare the RMS error. As noted in the source comment, first-order upwind momentum advection becomes noticeably diffusive at $\mathrm{Re} = 1000$ on a $51 \times 51$ grid—refining to $101 \times 101$ or upgrading momentum convection to TVD (`convectionTvdTerm`) is an excellent student project!
:::
