# External references / computational provenance

1. L. J. Dixon, U. Oktem, S. Paranjape, J. Trnka, Y. Xu, S.-Q. Zhang, *Multi-Loop Negative Geometries*, arXiv:2605.28926, submitted 27 May 2026. The paper gives the four-point loop-Amplituhedron geometry, the momentum-twistor chart, the logarithm integrand, the collective collinear-cut structure, the frozen-loop variable z, the finite functions F^(0)(z), F^(1)(z), and the contour extraction of the cusp anomalous dimension. https://arxiv.org/abs/2605.28926

2. N. Arkani-Hamed, J. M. Henn, T. Trnka, *Nonperturbative Negative Geometries: Amplitudes at Strong Coupling and the Amplituhedron*, JHEP 03 (2022) 108, arXiv:2112.06956. https://arxiv.org/abs/2112.06956

3. N. Arkani-Hamed, W. Flieger, J. M. Henn, A. Schreiber, J. Trnka, *Coulomb Branch Amplitudes from a Deformed Amplituhedron Geometry*, Phys. Rev. Lett. 132, 211601 (2024), arXiv:2311.10814. https://arxiv.org/abs/2311.10814

4. FEniCSx / UFL documentation: current project documentation lists DOLFINx 0.11.0.post0 and UFL 2026.1.0. https://docs.fenicsproject.org/

5. Firedrake documentation: current development branch documents finite-element PDE solving, PETSc coupling, multigrid, nonlinear preconditioning, MPI and high-order spaces. https://www.firedrakeproject.org/

6. deal.II: finite-element library; version 9.8.0 released 9 August 2026. https://dealii.org/

7. Meep documentation: FDTD electromagnetic simulation with 1D/2D/3D, anisotropic/dispersive materials and MPI. https://meep.readthedocs.io/en/master/

8. FiPy documentation: NIST finite-volume PDE solver for coupled systems. https://pages.nist.gov/fipy/en/latest/

9. COMSOL PDE documentation: equation-based PDE interfaces and coupled dependent variables. https://www.comsol.com/documentation

10. QuTiP 5.4 documentation: unitary, Lindblad, stochastic, Bloch-Redfield and non-Markovian dynamics. https://qutip.readthedocs.io/

11. pySecDec: numerical calculation of dimensionally regulated parameter integrals by sector decomposition. https://github.com/secdec-research/secdec. Used in `external/pysecdec/box_laurent.py` (version 1.6.6) as an independent evaluation of the regulated box, with spacelike and timelike diagonals; results in GATE_6_BOUNDS section 5.

12. OpenFOAM Foundation: OpenFOAM 14 released 14 July 2026. https://openfoam.org/release/14/

13. L. F. Alday, J. M. Henn, J. Sikorowski, *Higher loop mixed correlators in N=4 SYM*, arXiv:1301.0149. Source of the integral of x^p giving sin(pi p)/(pi p).

14. J. M. Henn, G. P. Korchemsky, B. Mistlberger, *The full four-loop cusp anomalous dimension in N=4 super Yang-Mills and QCD*, arXiv:1911.10174. Alphabet and boundary condition at x = -1.

15. T. Bargheer, C. Bercini, A. Fernandes, V. Goncalves, J. Mann, arXiv:2406.04294. Relates the cusp anomalous dimension to the discontinuity of F across the negative axis; an independent expression for the two-loop function.

16. E. Remiddi, J. A. M. Vermaseren, *Harmonic polylogarithms*, Int. J. Mod. Phys. A15 (2000) 725, arXiv:hep-ph/9905237. Shuffle algebra, extraction of trailing zeros, expansions at 0 and under x -> 1/x.

17. K. Ihara, M. Kaneko, D. Zagier, *Derivation and double shuffle relations for multiple zeta values*, Compositio Math. 142 (2006) 307. The regularised double shuffle relations solved in `geocusp.hpl_exact`.

18. K.-T. Chen, *Iterated path integrals*, Bull. Amer. Math. Soc. 83 (1977) 831; F. Brown, *Iterated integrals in quantum field theory*, in Geometric and Topological Methods for Quantum Field Theory, Cambridge University Press, 2013. Composition of paths and tangential base points.

19. Arb / python-flint: ball arithmetic with rigorous error bounds. https://flintlib.org/ and https://github.com/flintlib/python-flint. Used in `geocusp.rigorous` (version 0.9.0) to enclose the Mellin–Barnes values.

20. JAX: automatic differentiation. https://github.com/jax-ml/jax. Used in `geocusp.contour_integral.jacobian_autodiff` to check the Jacobian of the contour map.

21. K. Aomoto, M. Kita, *Theory of Hypergeometric Functions*, Springer (2011). Twisted cycles and their regularisation, used in GATE_6_GLOBAL section 7.

22. H. Esnault, V. Schechtman, E. Viehweg, *Cohomology of local systems on the complement of hyperplanes*, Invent. Math. 109 (1992) 557. The Aomoto complex computes the twisted cohomology for generic exponents.

23. SageMath, in the modular distribution passagemath (version 10.8.14). https://github.com/passagemath/passagemath. Used in `external/sage/twisted_cohomology.py` for the Orlik–Solomon algebra and the Aomoto complex.

24. D. Corradini, C. Vergu, S.-Q. Zhang, *Residues on Permanent Pinches: Finite Integrals and Leading Divergences*, arXiv:2609.02300 (2026). Conjectures, as a heuristic checked on examples, that leading IR divergences are integrals of residue forms over desingularised permanent-pinch varieties (ordinary blow-ups, integer powers, no cross-ratio weights; the integration contour on the bubble pinch is left ambiguous, "the ambiguity in the choice of contour reflects the multivalued nature of the leading divergent parts"). For the four-point insertion the Lorentzian -i0 fixes that contour: the path between the lips of z = -1 (CUSP_LOCAL_MODEL section 12).

25. L. F. Alday, J. M. Henn, J. Plefka, T. Schuster, *Scattering into the fifth dimension of N=4 super Yang-Mills*, JHEP 01 (2010) 077, arXiv:0908.0684. The Coulomb-branch (Higgs) regulator; the one-loop box at small mass.

26. J. M. Henn, S. G. Naculich, H. J. Schnitzer, M. Spradlin, *Higgs-regularized three-loop four-gluon amplitude in N=4 SYM: exponentiation and Regge limits*, JHEP 04 (2010) 038, arXiv:1001.1358. The cusp anomalous dimension in the Higgs regulator, to three loops.

27. E. Gardi, F. Herzog, S. Jones, Y. Ma, J. Schlenk, *The on-shell expansion: from Landau equations to the Newton polytope*, JHEP 07 (2023) 197, arXiv:2211.14845. Regions of the method of regions from the Landau equations and the Newton polytope.

The software adapters in this repository are capability mappings, not claims that each package is a direct proof tool for the amplituhedron itself.
