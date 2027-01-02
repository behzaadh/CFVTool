# cfvtool4py

Solves convection, diffusion and reaction equations with the finite-volume method, in 1D, 2D and 3D. The calculations run in C++ (the library [CFVTool](https://github.com/behzaadh/CFVTool)), and you write only Python.

```bash
pip install cfvtool4py
```

This works on Windows, Linux and macOS, with Python 3.10 or later. You need no compiler.

For large problems on Windows or Linux, install it with Intel oneMKL (about 250 MB). CFVTool then solves the equations on several threads:

```bash
pip install "cfvtool4py[mkl]"
```

## First simulation

Flow carries a warm front into a cold channel, while heat also spreads by diffusion:

```python
import cfvtool4py as cfv

mesh = cfv.createMesh2D(100, 50, 2.0, 1.0)      # 100 x 50 cells, 2 m x 1 m

bc = cfv.createBC(mesh)                         # all sides: no gradient
bc.left.a, bc.left.b, bc.left.c = 0, 1, 1       # left side: phi = 1
M_bc, rhs_bc = cfv.boundaryCondition(bc)

u = cfv.createFaceVariable(mesh, 1.0)           # velocity in x [m/s]
u.yvalue = 0.0
D = cfv.createFaceVariable(mesh, 0.01)          # diffusion coefficient [m^2/s]
M = cfv.convectionUpwindTerm(u) - cfv.diffusionTerm(D) + M_bc

phi = cfv.createCellVariable(mesh, 0.0)         # cold at the start
dt = 0.01                                       # time step [s]
solver = cfv.PDESolver()
for step in range(100):
    M_t, rhs_t = cfv.transientTerm(phi, dt)
    phi = solver.solvePDE(mesh, M_t + M, rhs_t + rhs_bc)

print("mean value after 1 s:", phi.interior.mean())
cfv.exportVtu(mesh, phi, "front.vtu")           # for ParaView
```

`phi.interior` is a NumPy array with one value per cell. To see the front, run `pip install matplotlib` and add:

```python
import matplotlib.pyplot as plt

plt.pcolormesh(mesh.facecenters.x, mesh.facecenters.y, phi.interior.T)
plt.colorbar(label="phi")
plt.xlabel("x [m]")
plt.ylabel("y [m]")
plt.show()
```

## More

- [Step-by-step installation](https://behzaadh.github.io/CFVTool/getting_started/ready_packages.html), also for beginners
- [Guide to the finite-volume method](https://behzaadh.github.io/CFVTool/) with tutorials
- [All functions of the interface](https://github.com/behzaadh/CFVTool/blob/main/interfaces/README.md#python), and `help(cfvtool4py.solvePDE)` in Python

CFVTool is based on the MATLAB toolbox [FVTool](https://github.com/FiniteVolumeTransportPhenomena/FVTool). License: BSD 2-Clause.
