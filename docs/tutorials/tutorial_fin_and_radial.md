# Tutorial 2: 2D Cooling Fin (Robin BCs) & Polar Half-Ring

In this tutorial you will learn two things that many real problems need:
1. Setting **2D Robin (convective) boundary conditions** with the right sign convention (`Examples/heat_conduction_fin.cpp`).
2. Solving PDEs on **curved (polar/annular) grids** without changing a single operator call (`Examples/diffusion_radial_2d.cpp`).

## Part A: 2D Aluminum Cooling Fin (`heat_conduction_fin.cpp`)

An aluminum fin of length $L = 10\text{ cm}$ and thickness $W = 1\text{ cm}$ ($k = 237\text{ W/(m}\cdot\text{K)}$) has a hot base at $T_{\text{base}} = 373.15\text{ K}$ (`Left`). The other three exposed faces (`Right`, `Top`, `Bottom`) lose heat to room air ($T_{\text{air}} = 298.15\text{ K}$) with heat transfer coefficient $h = 10\text{ W/(m}^2\cdot\text{K)}$:

$$
-k\,\frac{\partial T}{\partial n} = h\,(T - T_{\text{air}})
$$

Because CFVTool's Robin form $A\,\frac{\partial T}{\partial x_i} + B\,T = C$ uses the **axis direction** rather than the outward normal:
- `Right` ($+x$ outward) and `Top` ($+y$ outward) use $A = +k/h,\; B = 1,\; C = T_{\text{air}}$.
- `Bottom` ($-y$ outward) uses **$A = -k/h$**, $B = 1,\; C = T_{\text{air}}$.

```cpp
auto m = createMesh2D(50, 20, 0.1, 0.01); // 10 cm x 1 cm
auto BC = createBC(m.MS);
setDirichlet(BC.Left, 373.15);

// Notice the minus sign on BC.Bottom
for (auto [side, a] : {
         std::pair(&BC.Right,  +k / h),
         std::pair(&BC.Top,    +k / h),
         std::pair(&BC.Bottom, -k / h)})
{
    side->A.setConstant(a);
    side->B.setOnes();
    side->C.setConstant(298.15);
}

const auto [Mbc, RHSbc] = boundaryCondition(BC);
const auto T = solvePDE(m.MS,
                        diffusionTerm(harmonicMean(createCellVariable(m.MS, k))) + Mbc,
                        RHSbc);
exportVtu(m.MS, T, "output/heat_conduction_fin.vtu");
```

Because the fin is thin ($W \ll L$), the cross-section average matches the classical 1D fin analytical formula (*Versteeg Example 4.3*, with convective tip):

$$
T(x) = T_{\text{air}} + (T_{\text{base}} - T_{\text{air}})
\frac{\cosh\!\left(s(L - x)\right) + \frac{h}{sk}\sinh\!\left(s(L - x)\right)}
     {\cosh(sL) + \frac{h}{sk}\sinh(sL)},
\qquad s = \sqrt{\frac{2h}{kW}}
$$

to within **$0.001\text{ K}$** (the example accepts up to $0.05\text{ K}$).

## Part B: Transient Diffusion in a Polar Half-Ring (`diffusion_radial_2d.cpp`)

The same operators also work in polar coordinates $(r, \theta)$. This example uses the half-annulus $1 \le r \le 11,\; 0 \le \theta \le \pi$:

```cpp
const int Nr = 10, Ntheta = 20;
VectorXd r     = VectorXd::LinSpaced(Nr + 1, 1.0, 11.0);
VectorXd theta = VectorXd::LinSpaced(Ntheta + 1, 0.0, pi);
auto m = createMeshRadial2D(r, theta); // Sets Dimension = eRadial_2D (2.8)

auto BC = createBC(m.MS);
setDirichlet(BC.Left, 2.0);               // Inner arc r = 1:  phi = 2
setDirichlet(BC.Right, 0.0);              // Outer arc r = 11: phi = 0 ...
setDirichlet(BC.Right, 3.0, 0, Ntheta/2); // ... except first half: phi = 3
setDirichlet(BC.Top, 0.0);                // theta = pi: phi = 0
setDirichlet(BC.Bottom, 0.0);             // theta = 0:  phi = 0

// Exact same operator calls as Cartesian StaticGeometry applies r_f/(r_P dr) & 1/(r_P dtheta)
const SpMat Mdiff = diffusionTerm(harmonicMean(createCellVariable(m.MS, 1.0)));
const auto [Mbc, RHSbc] = boundaryCondition(BC);

auto c = createCellVariable(m.MS, 0.1, &BC);
for (int n = 0; n < 200; ++n)
{
    const auto [Mt, RHSt] = transientTerm(c, 0.1);
    c = solvePDE(m.MS, Mt - Mdiff + Mbc, RHSt + RHSbc);
}
exportVtu(m.MS, c, "output/diffusion_radial_2d.vtu");
```

Look at the top-right panel of the gallery image on the [Home Page](../index.rst): `VtuWriter` automatically maps $(r, \theta) \to (r\cos\theta, r\sin\theta)$ so the half-ring opens directly with its true curved geometry in ParaView.

:::{figure} ../figures/fig_06_coordinate_systems.png
:width: 96%

**Why the polar code looks identical to Cartesian code:** `createMeshRadial2D` tags the mesh as `eRadial_2D`, telling `StaticGeometry` to supply the radial area ratio $r_f / (r_P \Delta r)$ and azimuthal arc-length scale $h = r_P$ automatically to every operator.
:::
