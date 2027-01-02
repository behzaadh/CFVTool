# References & Further Reading

The educational structure, theoretical derivations, and verification benchmarks in this site draw on the following foundational textbooks, papers, and open-source toolboxes:

## Core CFD & Finite Volume Method Textbooks

1. **Versteeg, H. K., & Malalasekera, W. (2007).** *An Introduction to Computational Fluid Dynamics: The Finite Volume Method* (2nd ed.). Pearson Education Limited / Prentice Hall.
   - Primary pedagogical inspiration for Chapters 1–8 of this guide (conservation laws, diffusion benchmarks Ex. 4.1–4.3, Peclet number & convection–diffusion Ex. 5.1, Sweby TVD flux limiters, SIMPLE pressure–velocity coupling, transient $\theta$-schemes, and verification/grid independence).
2. **Patankar, S. V. (1980).** *Numerical Heat Transfer and Fluid Flow*. Hemisphere Publishing / Taylor & Francis.
   - Classic formulation of harmonic diffusivity averaging, source-term linearization ($S_P \le 0$), and the SIMPLE algorithm.
3. **Moukalled, F., Mangani, L., & Darwish, M. (2016).** *The Finite Volume Method in Computational Fluid Dynamics: An Advanced Introduction with OpenFOAM and Matlab*. Springer.
   - Second textbook of this guide, for more depth: interface diffusivity (Section 8.4), linear solvers (Chapter 10), convection schemes and deferred correction (Chapter 11), high-resolution schemes, the convection boundedness criterion and TVD (Chapter 12), transient schemes (Chapter 13), and Rhie–Chow interpolation with SIMPLE on collocated grids (Chapter 15).
4. **Crank, J. (1975).** *The Mathematics of Diffusion* (2nd ed.). Oxford University Press.
   - Analytical series and `erf` solutions used to verify CFVTool's 1D Cartesian and spherical transient diffusion examples.

## Benchmark Papers

5. **Ghia, U., Ghia, K. N., & Shin, C. T. (1982).** High-Re solutions for incompressible flow using the Navier–Stokes equations and a multigrid method. *Journal of Computational Physics*, 48(3), 387–411.
   - Numerical reference solution for the centerline velocities in `Examples/lid_driven_cavity.cpp`.
6. **Rhie, C. M., & Chow, W. L. (1983).** Numerical study of the turbulent flow past an airfoil with trailing edge separation. *AIAA Journal*, 21(11), 1525–1532.
   - Foundation of `CFVTool::RhieChow`.
7. **Sweby, P. K. (1984).** High resolution schemes using flux limiters for hyperbolic conservation laws. *SIAM Journal on Numerical Analysis*, 21(5), 995–1011.
   - Mathematical TVD bounds and the $r$–$\psi(r)$ diagram used in `CFVTool::fluxLimiter`.

## Related Open-Source Finite Volume Toolboxes

8. **Eftekhari, A. A. et al.** — The [FiniteVolumeTransportPhenomena](https://github.com/FiniteVolumeTransportPhenomena) toolbox family:
   - [FVTool](https://github.com/FiniteVolumeTransportPhenomena/FVTool) (MATLAB — original inspiration for CFVTool)
   - [PyFVTool](https://github.com/FiniteVolumeTransportPhenomena/PyFVTool) (Python — documentation site inspiration)
   - [JFVTool.jl](https://github.com/FiniteVolumeTransportPhenomena/JFVTool.jl) (Julia)
9. **Mikofski, M.** — [IAPWS_IF97](https://github.com/mikofski/IAPWS_IF97) (origin of CFVTool's optional steam tables in `src/physics/SteamTables.cpp`).
