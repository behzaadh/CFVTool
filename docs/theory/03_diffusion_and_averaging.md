# 3. Finite Volume Method for Diffusion Problems

:::{admonition} Learning Objectives
:class: tip
Based on *Versteeg & Malalasekera (2nd ed.), Chapter 4*. For more depth, see *Moukalled et al. (2016), Chapter 8* (diffusion) *and Section 14.1* (source terms).
- Derive the 1D and 2D FVM diffusion stencils ($a_W, a_E, a_S, a_N, a_P$) and show that fluxes are conserved.
- Understand why **harmonic averaging** (`harmonicMean`) is needed across discontinuous diffusivity / permeability interfaces.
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

:::{note}
**Sign of $a_P$:** here $a_P$ is the diagonal entry of `diffusionTerm`, which is negative because the matrix represents $+\nabla\cdot(\mathcal{D}\nabla\phi)$. Textbooks, and [Chapter 5](05_convection_diffusion_and_tvd.md), write the same balance as $a_P\phi_P = \sum a_{nb}\phi_{nb} + S$ with a **positive** $a_P$. It is the same equation multiplied by $-1$.
:::

:::{figure} ../figures/fig_07_diffusion_stencil.png
:name: fig-diffusion-stencil
:width: 100%

**Diffusion stencil & global conservation:** (left) 2D 5-point stencil linking cell $P$ to $W, E, S, N$; (right) Telescoping flux cancellation across interior faces shows that summing all control-volume equations leaves only the domain boundary fluxes $J_{\text{in}}$ and $J_{\text{out}}$.
:::

## Why Harmonic Averaging Is Essential (`harmonicMean`)

What if the diffusivity $\mathcal{D}$ jumps abruptly between neighboring cells—for example, a steel wall bonded to insulation, or a high-permeability sandstone next to shale?

Suppose cell $P$ has conductivity $k_1$ and width $\Delta x_P$, while neighbor $E$ has $k_2$ and width $\Delta x_E$. Requiring the heat flux $q_f$ to be continuous across the interface $f$ treats the two half-cells as **thermal resistors in series**:

$$
q_f = k_1 \frac{T_f - T_P}{\Delta x_P / 2} = k_2 \frac{T_E - T_f}{\Delta x_E / 2}
\;\;\Longrightarrow\;\;
k_f = \frac{k_1 k_2 (\Delta x_P + \Delta x_E)}{k_2 \Delta x_P + k_1 \Delta x_E}
$$

This is the **weighted harmonic mean** (*Versteeg & Malalasekera, Section 4.2, use the arithmetic mean; Moukalled et al., Section 8.4, derive the harmonic one*), implemented in `CFVTool::harmonicMean(phi)`:

- If one cell is impermeable ($k_1 = 0$), the harmonic mean gives $k_f = 0$ (no flux, as it should be), whereas the arithmetic mean gives $k_f = k_2 / 2$ on equal cells, which lets heat through an insulating wall.
- For the composite slab of `Examples/coupled_domains.cpp`, `harmonicMean` gives the exact piecewise-linear solution (up to rounding) on any grid with a face at the interface. `arithmeticMean` gives an error of 2.1 K on 8 cells.

:::{figure} ../figures/fig_08_harmonic_vs_arithmetic.png
:name: fig-harmonic-vs-arith
:width: 100%

**Harmonic vs. arithmetic face averaging on a composite wall ($k_1 = 0.1$, $k_2 = 0.5$):** (left) Equivalent series thermal resistance across interface $f$; (right) The slab of `Examples/coupled_domains.cpp`, calculated with CFVTool on 8 cells: `harmonicMean` matches the exact temperature up to rounding, while the largest error with `arithmeticMean` is $2.1\text{ K}$.
:::

```cpp
// Use harmonicMean() for a diffusivity or permeability that varies between cells.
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
When $S_P \le 0$, adding $\beta = -S_P \ge 0$ increases the diagonal dominance of $-\mathbf{M}_{\text{diff}} + \mathbf{M}_{\text{lin}}$, which keeps the solution bounded. If a reaction term has $S_P > 0$, move it explicitly to the RHS or linearize carefully around the previous Newton iterate.
:::

## Worked Textbook Benchmarks (Versteeg Ch. 4)

Let's test CFVTool's diffusion discretization against the three classic benchmarks in *Versteeg & Malalasekera, Chapter 4*:

1. **Example 4.1 — Source-free rod conduction:** $L = 0.5\text{ m}$, $k = 1000\text{ W/(m}\cdot\text{K)}$, $T_A = 100^\circ\text{C}$, $T_B = 500^\circ\text{C}$. Exact solution: $T(x) = 800 x + 100$. Central differences are exact for linear profiles, so **5 cells** already give the exact solution up to rounding.
2. **Example 4.2 — Plate with uniform heat generation:** $L = 0.02\text{ m}$, $k = 0.5$, $q = 10^6\text{ W/m}^3$, $T_A = 100^\circ\text{C}$, $T_B = 200^\circ\text{C}$. Exact parabola:
   $$T(x) = \left[\frac{T_B - T_A}{L} + \frac{q}{2k}(L - x)\right] x + T_A$$
3. **Example 4.3 — Cooling fin with insulated tip:** $L = 1\text{ m}$, $n^2 = hP/(kA) = 25\text{ m}^{-2}$, $T_B = 100^\circ\text{C}$, $T_\infty = 20^\circ\text{C}$, $dT/dx|_{x=L} = 0$. Exact solution:
   $$\frac{T(x) - T_\infty}{T_B - T_\infty} = \frac{\cosh\!\left(n(L - x)\right)}{\cosh(nL)}$$

:::{figure} ../figures/fig_09_diffusion_benchmarks.png
:name: fig-diffusion-benchmarks
:width: 100%

**CFVTool results for the examples of Versteeg & Malalasekera, Chapter 4:** (a) 1D rod conduction matches the exact linear profile on 5 cells; (b) 1D plate with uniform heat generation $q = 10^6\text{ W/m}^3$ converges from $N=5$ to $N=20$; (c) 1D cooling fin with linear sink $\beta = n^2$ and insulated tip matches the analytical $\cosh$ curve (compare with 2D `Examples/heat_conduction_fin.cpp`).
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

:::{dropdown} Student Self-Check: Sign of the Diffusion Term
Look closely at the two equations below in CFVTool:
1. Steady source-free diffusion: `SpMat M = diffusionTerm(Df) + Mbc;`
2. Steady diffusion with linear sink ($-\nabla\cdot(D\nabla T) + n^2 T = n^2 T_\infty$): `SpMat M = -diffusionTerm(Df) + linearSourceTerm(mesh, n2) + Mbc;`

Why does snippet 1 work **without** a minus sign, while snippet 2 **requires** `-diffusionTerm(Df)`?

**Answer:**
For pure source-free steady diffusion $\nabla\cdot(D\nabla T) = 0$, multiplying the interior equations by $-1$ changes nothing because the RHS is zero (and `Mbc` only acts on ghost rows). As soon as you add a transient term ($\partial T/\partial t$), convection ($\nabla\cdot(\mathbf{u}T)$), or source terms, **all terms must share one consistent sign**: because `diffusionTerm` builds $+\nabla\cdot(D\nabla\phi)$, it must enter with a **minus sign** (`-diffusionTerm`) to represent $-\nabla\cdot(D\nabla\phi)$.
:::
