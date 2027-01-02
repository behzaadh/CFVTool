# 3. Finite Volume Method for Diffusion Problems

:::{admonition} Learning Objectives
:class: tip
Based on *Versteeg & Malalasekera (2nd ed.), Chapter 4*:
- Derive the 1D and 2D FVM diffusion stencils ($a_W, a_E, a_S, a_N, a_P$) and prove exact flux conservation.
- Understand why **harmonic averaging** (`harmonicMean`) is mandatory across discontinuous diffusivity / permeability interfaces.
- Linearize source terms $\bar{S} = S_u + S_P\phi_P$ using `linearSourceTerm` and `constantSourceTerm`, obeying the $S_P \le 0$ boundedness rule.
- Verify FVM against Versteeg & Malalasekera's three classic diffusion benchmarks (Examples 4.1, 4.2, and 4.3).
:::

## Deriving the 1D & 2D Diffusion Stencil

Consider steady 1D diffusion with a source term $S$:

$$
\frac{d}{dx}\!\left(\mathcal{D}\frac{d\phi}{dx}\right) + S = 0
$$

Integrating over control volume $P$ from west face $w$ to east face $e$ gives the exact balance of diffusive fluxes:

$$
\left(\mathcal{D}\frac{d\phi}{dx}\right)_e - \left(\mathcal{D}\frac{d\phi}{dx}\right)_w + \bar{S}\,\Delta x_P = 0
$$

Using central differencing for the face gradients across cell-center distances $\delta x_e = \frac{1}{2}(\Delta x_P + \Delta x_E)$ and $\delta x_w = \frac{1}{2}(\Delta x_W + \Delta x_P)$, and dividing by $\Delta x_P$:

$$
\frac{1}{\Delta x_P}\left[
\mathcal{D}_e \frac{\phi_E - \phi_P}{\delta x_e}
- \mathcal{D}_w \frac{\phi_P - \phi_W}{\delta x_w}
\right] + \bar{S} = 0
$$

Collecting coefficients of $\phi_W, \phi_P, \phi_E$ yields the exact matrix row assembled by `CFVTool::diffusionTerm(Dface)` in `src/discretization/Discretization.cpp`:

$$
a_W = \frac{\mathcal{D}_w}{\delta x_w \Delta x_P}, \qquad
a_E = \frac{\mathcal{D}_e}{\delta x_e \Delta x_P}, \qquad
a_P = -(a_W + a_E)
$$

In 2D Cartesian coordinates, adding the north and south faces produces the classic **5-point stencil**:

$$
a_W \phi_W + a_E \phi_E + a_S \phi_S + a_N \phi_N + a_P \phi_P = -\bar{S},
\qquad a_P = -(a_W + a_E + a_S + a_N)
$$

:::{figure} ../figures/fig_07_diffusion_stencil.png
:name: fig-diffusion-stencil
:width: 100%

**Diffusion stencil & global conservation:** (left) 2D 5-point stencil linking cell $P$ to $W, E, S, N$; (right) Telescoping flux cancellation across interior faces proves that summing all control-volume equations leaves only the domain boundary fluxes $J_{\text{in}}$ and $J_{\text{out}}$.
:::

## Why Harmonic Averaging Is Essential (`harmonicMean`)

What if the diffusivity $\mathcal{D}$ jumps abruptly between neighboring cells—for example, a steel wall bonded to insulation, or a high-permeability sandstone next to shale?

Suppose cell $P$ has conductivity $k_1$ and width $\Delta x_P$, while neighbor $E$ has $k_2$ and width $\Delta x_E$. Requiring the heat flux $q_f$ to be continuous across the interface $f$ treats the two half-cells as **thermal resistors in series**:

$$
q_f = k_1 \frac{T_f - T_P}{\Delta x_P / 2} = k_2 \frac{T_E - T_f}{\Delta x_E / 2}
\;\;\Longrightarrow\;\;
k_f = \frac{k_1 k_2 (\Delta x_P + \Delta x_E)}{k_2 \Delta x_P + k_1 \Delta x_E}
$$

This is the **weighted harmonic mean**, implemented in `CFVTool::harmonicMean(phi)`:

- If one cell is impermeable ($k_1 = 0$), the harmonic mean gives $k_f = 0$ (zero flux, physically exact!), whereas the arithmetic mean gives $k_f = k_2 / 2$ (leaks right through a solid wall!).
- For a composite slab (`Examples/coupled_domains.cpp`), `harmonicMean` recovers the **exact** piecewise-linear analytical solution even on an 8-cell grid, whereas `arithmeticMean` introduces a large temperature error across the interface!

:::{figure} ../figures/fig_08_harmonic_vs_arithmetic.png
:name: fig-harmonic-vs-arith
:width: 100%

**Harmonic vs. arithmetic face averaging on a composite wall ($k_1 = 0.1$, $k_2 = 0.5$):** (left) Equivalent series thermal resistance across interface $f$; (right) On an 8-cell grid (`Examples/coupled_domains.cpp`), `harmonicMean` matches the exact analytical temperature to machine precision, while `arithmeticMean` misses the interface temperature by $2.1\text{ K}$.
:::

```cpp
// Always use harmonicMean() for variable diffusivity or permeability!
auto k_cell = createCellVariable(mesh, k_values);
auto k_face = harmonicMean(k_cell);
SpMat Mdiff = diffusionTerm(k_face);
```

## Source Term Linearization (`linearSourceTerm` & `constantSourceTerm`)

In many problems, the volumetric source depends on $\phi$ itself—for example, convective cooling along a fin $S(T) = -n^2 (T - T_\infty) = n^2 T_\infty - n^2 T$, or a chemical reaction $R(c) = -k c$.

Following *Versteeg & Malalasekera (Sec. 4.2)*, we split the source into a constant part and a linear part:

$$
\bar{S} = S_u + S_P \phi_P
$$

In CFVTool's standard sign convention $-\nabla\cdot(\mathcal{D}\nabla\phi) + \beta\phi + \gamma = 0$:
- `beta = -S_P` enters the **diagonal** of $\mathbf{M}$ via `linearSourceTerm(mesh, beta)` (or `linearSourceTerm(beta_field)`).
- `gamma = -S_u` enters the **right-hand side** via `-constantSourceTerm(mesh, gamma)`.

:::{important}
**Patankar's Boundedness Rule ($S_P \le 0$, i.e. $\beta \ge 0$):**
When $S_P \le 0$, adding $\beta = -S_P \ge 0$ increases the diagonal dominance of $-\mathbf{M}_{\text{diff}} + \mathbf{M}_{\text{lin}}$, guaranteeing a physically bounded solution! If a reaction term has $S_P > 0$, move it explicitly to the RHS or linearize carefully around the previous Newton iterate.
:::

## Worked Textbook Benchmarks (Versteeg Ch. 4)

Let's test CFVTool's diffusion discretization against the three classic benchmarks in *Versteeg & Malalasekera, Chapter 4*:

1. **Example 4.1 — Source-free rod conduction:** $L = 0.5\text{ m}$, $k = 1000\text{ W/(m}\cdot\text{K)}$, $T_A = 100^\circ\text{C}$, $T_B = 500^\circ\text{C}$. Exact solution: $T(x) = 800 x + 100$. Because FVM is second-order exact for linear profiles, even **5 cells** hit machine precision!
2. **Example 4.2 — Plate with uniform heat generation:** $L = 0.02\text{ m}$, $k = 0.5$, $q = 10^6\text{ W/m}^3$, $T_A = 100^\circ\text{C}$, $T_B = 200^\circ\text{C}$. Exact parabola:
   $$T(x) = \left[\frac{T_B - T_A}{L} + \frac{q}{2k}(L - x)\right] x + T_A$$
3. **Example 4.3 — Cooling fin with insulated tip:** $L = 1\text{ m}$, $n^2 = hP/(kA) = 25\text{ m}^{-2}$, $T_B = 100^\circ\text{C}$, $T_\infty = 20^\circ\text{C}$, $dT/dx|_{x=L} = 0$. Exact solution:
   $$\frac{T(x) - T_\infty}{T_B - T_\infty} = \frac{\cosh\!\left(n(L - x)\right)}{\cosh(nL)}$$

:::{figure} ../figures/fig_09_diffusion_benchmarks.png
:name: fig-diffusion-benchmarks
:width: 100%

**Verification against Versteeg & Malalasekera Chapter 4 benchmarks:** (a) 1D rod conduction matches the exact linear profile on 5 cells; (b) 1D plate with uniform heat generation $q = 10^6\text{ W/m}^3$ converges rapidly from $N=5$ to $N=20$; (c) 1D cooling fin with linear sink $\beta = n^2$ and insulated tip matches the analytical $\cosh$ curve (compare with 2D `Examples/heat_conduction_fin.cpp`).
:::

Here is how concise **Example 4.3 (Cooling Fin)** is in CFVTool:

```cpp
auto m = createMesh1D(20, 1.0);
auto BC = createBC(m.MS);
BC.Left.A(0,0) = 0; BC.Left.B(0,0) = 1; BC.Left.C(0,0) = 100.0; // Base T = 100 C
// Right tip stays insulated (default zero gradient: A=1, B=0, C=0)

const double n2 = 25.0, Tinf = 20.0;
const auto [Mbc, bbc] = boundaryCondition(BC);
const SpMat M = -diffusionTerm(createFaceVariable(m.MS, 1.0))
                + linearSourceTerm(m.MS, n2)
                + Mbc;
const VectorXd b = bbc + constantSourceTerm(m.MS, n2 * Tinf);
const CellVariable T = solvePDE(m.MS, M, b);
```

:::{dropdown} Student Self-Check: Sign of the Diffusion Term!
Look closely at the two equations below in CFVTool:
1. Steady source-free diffusion: `SpMat M = diffusionTerm(Df) + Mbc;`
2. Steady diffusion with linear sink ($-\nabla\cdot(D\nabla T) + n^2 T = n^2 T_\infty$): `SpMat M = -diffusionTerm(Df) + linearSourceTerm(mesh, n2) + Mbc;`

Why does snippet 1 work **without** a minus sign, while snippet 2 **requires** `-diffusionTerm(Df)`?

**Answer:**
For pure source-free steady diffusion $\nabla\cdot(D\nabla T) = 0$, multiplying the interior equations by $-1$ changes nothing because the RHS is zero (and `Mbc` only acts on ghost rows!). As soon as you add a transient term ($\partial T/\partial t$), convection ($\nabla\cdot(\mathbf{u}T)$), or source terms, **all terms must share one consistent sign**: because `diffusionTerm` builds $+\nabla\cdot(D\nabla\phi)$, it must enter with a **minus sign** (`-diffusionTerm`) to represent $-\nabla\cdot(D\nabla\phi)$.
:::
