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


## Recent work on the same objects (checked December 2026)

Each entry was found on arXiv and its number checked; the one-line notes say only how it bears on this repository.

28. S. Paranjape, M. Skowronek, M. Spradlin, A. Volovich, H.-C. Weng, *Landau analysis of one-cycle negative geometries*, arXiv:2604.22683 (2026). The four-point one-cycle negative geometries are singular only at $`z\in\{-1,0,\infty\}`$. Individual geometries can therefore be singular at $`z=-1`$; the unit-circle rule needs the full $`F^{(L)}`$ regular there (CUSP_LOCAL_MODEL section 12, the quarter-strip rule).
29. T. V. Brown, J. M. Henn, E. Mazzucchelli, J. Trnka, *All-loop leading singularities of Wilson loops*, arXiv:2503.17185 (2025).
30. D. Chicherin, J. Henn, E. Mazzucchelli, J. Trnka, Q. Yang, S.-Q. Zhang, *Geometric Landau analysis and symbol bootstrap*, arXiv:2508.05443 (2025).
31. D. Chicherin, J. M. Henn, *Symmetry properties of Wilson loops with a Lagrangian insertion*, arXiv:2202.05596 (2022).
32. D. Chicherin, J. M. Henn, *Pentagon Wilson loop with Lagrangian insertion at two loops in N=4 super Yang-Mills theory*, JHEP 07 (2022) 038, arXiv:2204.00329. The data a five-point test of the edge statement would need (GATE_6_PROOF, five points).
33. S. Abreu, D. Chicherin, V. Sotnikov, S. Zoia, *Two-loop five-point two-mass planar integrals and double Lagrangian insertions in a Wilson loop*, JHEP 10 (2024) 167, arXiv:2408.05201.
34. D. Chicherin, J. Henn, J. Trnka, S.-Q. Zhang, *Positivity properties of five-point two-loop Wilson loops with Lagrangian insertion*, JHEP 04 (2025) 022, arXiv:2410.11456.
35. S. Carrôlo, D. Chicherin, J. Henn, Q. Yang, Y. Zhang, *Hexagonal Wilson loop with Lagrangian insertion at two loops in N=4 super Yang-Mills theory*, JHEP 07 (2025) 214, arXiv:2505.01245.
36. D. Chicherin, J. Henn, Y. Xu, S.-Q. Zhang, Y. Zhang, *Three-loop pentagonal Wilson loop with Lagrangian insertion*, arXiv:2512.17881 (2025).
37. R. Glew, T. Lukowski, *Positive and negative ladders in loop space*, arXiv:2411.14989 (2024).
38. Z. Li, *Integrating the full four-loop negative geometries and all-loop ladder-type negative geometries in ABJM theory*, arXiv:2402.17023 (2024).
39. M. Lagares, *Line defects and scattering amplitudes in the context of the AdS/CFT correspondence*, PhD thesis, arXiv:2509.14018 (2025).
40. E. Mazzucchelli, *Positive singularities and volumes in scattering amplitudes*, PhD thesis, arXiv:2608.15606 (2026).
41. W. Flieger, J. Henn, A. Schreiber, J. Trnka, *Two-loop four-point amplitudes on the Coulomb branch of N=4 super Yang-Mills*, arXiv:2501.09454 (2025).
42. F. Calisto, S. Hegde, M. Lagares, E. Mazzucchelli, *Deformed amplituhedra and interpolating anomalous dimensions on the Coulomb branch*, arXiv:2610.39052 (2026). Related to the uniform-mass regulator of GATE_6_BOUNDS section 4.

## Landau analysis, pinches and integration cycles

43. L. D. Landau, *On analytic properties of vertex parts in quantum field theory*, Nucl. Phys. 13 (1959) 181; S. Coleman, R. E. Norton, *Singularities in the physical region*, Nuovo Cim. 38 (1965) 438. Pinch surfaces of the integration contour.
44. C. Vergu, *Landau analysis in momentum space with massless particles: an amuse bouche*, arXiv:2512.12763 (2025).
45. C. Fevola, S. Mizera, S. Telen, *Landau singularities revisited: computational algebraic geometry for Feynman integrals*, Phys. Rev. Lett. 132 (2024) 101601, arXiv:2311.14669.
46. H. S. Hannesdottir, A. J. McLeod, M. D. Schwartz, C. Vergu, *Implications of the Landau equations for iterated integrals*, arXiv:2109.09744 (2021); H. Hannesdottir, A. McLeod, M. D. Schwartz, C. Vergu, *The Landau bootstrap*, arXiv:2410.02424 (2024).
47. H. S. Hannesdottir, S. Mizera, *What is the iε for the S-matrix?*, arXiv:2204.02988. Contour deformations and the iε, compare GATE_6_CONTOUR.
48. M. Kapranov, *Landau singularities and convex geometry*, arXiv:2609.27508 (2026).
49. W. Flieger, W. J. Torres Bobadilla, *Landau and leading singularities in arbitrary space-time dimensions*, arXiv:2210.09872; J. Henn, R. Ma, K. Yan, Y. Zhang, *Four-dimensional differential equations for the leading divergences of dimensionally-regulated loop integrals*, arXiv:2211.13967.
50. M. Berghoff, E. Panzer, *Hierarchies in relative Picard–Lefschetz theory*, J. Geom. Phys. 216 (2025) 105539, arXiv:2212.06661. Picard–Lefschetz theory for Feynman integrals; divergent integrals are left aside there, which is where Gate 6 sits.
51. Ö. Ceyhan, M. Marcolli, *Feynman integrals and motives of configuration spaces*, Commun. Math. Phys. (2012), arXiv:1012.5485. Blow-ups and residues in position space.
52. P. Mastrolia, S. Mizera, *Feynman integrals and intersection theory*, JHEP 02 (2019) 139, arXiv:1810.03818; S. Mizera, *Status of intersection theory and Feynman integrals*, arXiv:2002.10476; G. Brunello, V. Chestnov, G. Crisanti, H. Frellesvig, M. K. Mandal, P. Mastrolia, *Intersection numbers, polynomial division and relative cohomology*, arXiv:2401.01897. Twisted (co)homology, the setting of the target of GATE_6_PROOF section 6.
53. M. Beneke, V. A. Smirnov, *Asymptotic expansion of Feynman integrals near threshold*, Nucl. Phys. B 522 (1998) 321, arXiv:hep-ph/9711391; A. Pak, A. Smirnov, *Geometric approach to asymptotic expansion of Feynman integrals*, Eur. Phys. J. C 71 (2011) 1626, arXiv:1011.4863. The method of regions; the tie plane of GATE_6_CLOSURE section 3 is its Newton-polytope condition.

## Software for the computations, figures and geometry

54. A. Meurer et al., *SymPy: symbolic computing in Python*, PeerJ Computer Science 3 (2017) e103. The exact algebra: charts, residues, blow-ups, fans and the normal-crossings checks.
55. The mpmath developers, *mpmath: a Python library for arbitrary-precision floating-point arithmetic*, https://mpmath.org/. Arbitrary precision and the interval arithmetic (`mpmath.iv`) of the certificate and the phase bound.
56. J. D. Hunter, *Matplotlib: A 2D graphics environment*, Computing in Science & Engineering 9 (2007) 90. Every figure in `docs/figures`, the windows' plots, the default renderer.
57. ParaView (Kitware), https://www.paraview.org/, and VTK, https://vtk.org/. Scientific renders through `pvbatch`, ParaView states, contours of the explorer's slices; in-process VTK renders.
58. Blender (Blender Foundation), https://www.blender.org/. Renders with the Cycles path tracer, and `.blend` files.
59. SALOME, https://www.salome-platform.org/, and FreeCAD, https://www.freecad.org/. The scenes as exact solids (STEP, BREP, STL), through SALOME's GEOM module and FreeCAD's Part workbench.
60. C. Geuzaine, J.-F. Remacle, *Gmsh: a three-dimensional finite element mesh generator with built-in pre- and post-processing facilities*, Int. J. Numer. Meth. Engng 79 (2009) 1309. Surface meshes of the exported STEP files.
61. P. A. Baikov, *Explicit solutions of the multi-loop integral recurrence relations and its application*, Nucl. Instrum. Meth. A 389 (1997) 347, arXiv:hep-ph/9611449. The Baikov variables of `twisted_basis`.
62. R. N. Lee, A. A. Pomeransky, *Critical points and number of master integrals*, JHEP 11 (2013) 165, arXiv:1308.6676. The count of critical points behind the dimension 3.
63. J. Huh, *The maximum likelihood degree of a very affine variety*, Compos. Math. 149 (2013) 1245, arXiv:1207.0553; T. Bitoun, C. Bogner, R. P. Klausen, E. Panzer, *Feynman integral relations from parametric annihilators*, Lett. Math. Phys. 109 (2019) 497, arXiv:1712.09215. The number of critical points as the signed Euler characteristic, and as the number of master integrals.
64. N. Arkani-Hamed, J. L. Bourjaily, F. Cachazo, J. Trnka, *Local integrals for planar scattering amplitudes*, JHEP 06 (2012) 125, arXiv:1012.6032. The d log form of the box integrand: the closest known material to Proposition S of GATE_6_PROOF (recalled, not re-read for this use).
65. R. Britto, F. Cachazo, B. Feng, *Generalized unitarity and one-loop amplitudes in N=4 super-Yang-Mills*, Nucl. Phys. B 725 (2005) 275, arXiv:hep-th/0412103. The quadruple-cut points, whose light cones are the set z = -1 of Proposition S.
66. J. M. Drummond, J. Henn, V. A. Smirnov, E. Sokatchev, *Magic identities for conformal four-point integrals*, JHEP 01 (2007) 064, arXiv:hep-th/0607160. Dual conformal invariance of the box integrals.

67. A. A. Beilinson, J. Bernstein, P. Deligne, *Faisceaux pervers*, Astérisque 100 (1982), section 4.1: Artin's vanishing theorem for perverse sheaves on affine varieties (Théorème 4.1.1) and the t-exactness of quasi-finite affine morphisms. Used in Propositions K and K′ (GATE_6_PROOF, parts 11 and 14); its section 5 (purity of intersection complexes) gives the weight in the prediction of run 26.

68. P. Deligne, *Équations différentielles à points singuliers réguliers*, Lecture Notes in Math. 163, Springer (1970), chapter II: the comparison between algebraic de Rham cohomology with a regular singular connection and the cohomology of its local system. Used in parts 10, 11, 13, 14 and 16 of GATE_6_PROOF.

69. A. Andreotti, T. Frankel, *The Lefschetz theorem on hyperplane sections*, Ann. of Math. 69 (1959) 713–717: a smooth affine variety of complex dimension n has the homotopy type of a CW complex of dimension at most n. Used in Lemma L (GATE_6_PROOF, part 13) and in part 16.

70. A. Hatcher, *Algebraic Topology*, Cambridge University Press (2002), section 3.A (Theorem 3A.3): the universal coefficient theorem for homology over a principal ideal domain. Used in Lemma L (GATE_6_PROOF, part 13), with the ring of germs of holomorphic functions of $`\eta`$ at 0.

71. R. C. Lyndon, *Cohomology theory of groups with a single defining relation*, Ann. of Math. 52 (1950) 650–665: the presentation complex of a one-relator group whose relator is not a proper power is aspherical; R. H. Fox, *Free differential calculus I*, Ann. of Math. 57 (1953) 547–560: the cochain complex with local coefficients. Used at the tacnodes in Proposition K′ (GATE_6_PROOF, part 14).

72. J. Milnor, *Singular points of complex hypersurfaces*, Annals of Mathematics Studies 61, Princeton University Press (1968): the Milnor fibration and the local conic structure. Used at the vertex of the cone at infinity in Proposition K′ and Proposition M (GATE_6_PROOF, parts 14 and 15).

73. P. Deligne, *Cohomologie étale (SGA 4½)*, Lecture Notes in Math. 569, Springer (1977): the Grothendieck–Lefschetz trace formula ("Rapport sur la formule des traces") and Kummer sheaves ("Sommes trig."); P. Deligne, *La conjecture de Weil. II*, Publ. Math. IHÉS 52 (1980) 137–252: the weights of compactly supported cohomology (3.3.1). Used in the finite-field checks of runs 26 and 27 (GATE_6_PROOF, parts 14 and 15). Also, in SGA 4½, L. Illusie's Appendice to "Th. finitude": Appendice 1.3.3 (i), that $`Rj_*`$ of a locally constant sheaf tamely ramified along a divisor with normal crossings relative to the base commutes with base change, and Appendice 2.4, that the specialisation maps are isomorphisms when $`Rf_*`$ commutes with base change and $`f`$ is locally acyclic (in the re-typeset edition these are 5.1.3, example 3 (i), and 5.2.4); relative normal crossings as in SGA 1, Exposé XIII 2.1, which the Appendice cites. Used in Proposition GR (part 17).

74. N. Beisert, B. Eden, M. Staudacher, *Transcendentality and crossing*, J. Stat. Mech. (2007) P01021, arXiv:hep-th/0610251; B. Basso, G. P. Korchemsky, J. Kotański, *Cusp anomalous dimension in maximally supersymmetric Yang-Mills theory at strong coupling*, Phys. Rev. Lett. 100 (2008) 091601, arXiv:0708.3933; L. F. Alday, J. Maldacena, *Gluon scattering amplitudes at strong coupling*, JHEP 06 (2007) 064, arXiv:0705.0303. The cusp anomalous dimension at all couplings and its strong-coupling end (PHYSICAL_SCALE section 2).

75. G. P. Korchemsky, A. V. Radyushkin, *Renormalization of the Wilson loops beyond the leading order*, Nucl. Phys. B 283 (1987) 342; S. Moch, J. A. M. Vermaseren, A. Vogt, *The three-loop splitting functions in QCD: the non-singlet case*, Nucl. Phys. B 688 (2004) 101, arXiv:hep-ph/0403192; A. Grozin, J. M. Henn, G. P. Korchemsky, P. Marquard, *The three-loop cusp anomalous dimension in QCD*, Phys. Rev. Lett. 114 (2015) 062006, arXiv:1409.0023. The QCD cusp through three loops (PHYSICAL_SCALE section 3).

76. A. V. Kotikov, L. N. Lipatov, A. I. Onishchenko, V. N. Velizhanin, *Three-loop universal anomalous dimension of the Wilson operators in N=4 SUSY Yang-Mills model*, Phys. Lett. B 595 (2004) 521, arXiv:hep-th/0404092. The principle of maximal transcendentality (PHYSICAL_SCALE, check P1).

77. A. Denner, S. Pozzorini, *One-loop leading logarithms in electroweak radiative corrections. I. Results*, Eur. Phys. J. C 18 (2001) 461, arXiv:hep-ph/0010201, eqs. (2.7), (2.8), (3.7), (B.10), (B.16). The leading soft-collinear factor with a massive gauge boson (PHYSICAL_SCALE section 4).

78. Particle Data Group, S. Navas et al., *Review of Particle Physics*, Phys. Rev. D 110 (2024) 030001; review 10, *Electroweak model and constraints on new physics* (J. Erler, A. Freitas): the MS-bar couplings at M_Z and eq. (10.62) for M_W. The inputs of the electroweak example (PHYSICAL_SCALE section 4).

79. D. Carney, L. Chaurette, D. Neuenfeld, G. W. Semenoff, *Infrared quantum information*, Phys. Rev. Lett. 119 (2017) 180502, arXiv:1706.03782. The entropy of soft radiation (PHYSICAL_SCALE section 5, exploratory, not used).

80. T. Oaku, N. Takayama, *An algorithm for de Rham cohomology groups of the complement of an affine variety via D-module computation*, J. Pure Appl. Algebra 139 (1999) 201–233, doi:10.1016/S0022-4049(99)00012-2, arXiv:math/9801114. The de Rham cohomology of a localised module as its integration; used in GATE_6_PROOF part 16.

81. T. Oaku, N. Takayama, *Algorithms for D-modules — restriction, tensor product, localization, and local cohomology groups*, J. Pure Appl. Algebra 156 (2001) 267–308, doi:10.1016/S0022-4049(00)00004-9, arXiv:math/9805006. The integration algorithm (the $`b`$-function along the weight $`(-w,w)`$ and the truncation at its largest integer root) that part 16 follows to its last step.

82. V. Levandovskyy, D. Andres, `dmodapp.lib` (version 4.1.3.0) and D. Andres, `dmodloc.lib` (version 4.1.2.0), libraries of Singular 4.4 (https://www.singular.uni-kl.de): `integralModule`, `Dlocalization`; with T. Oaku, N. Takayama, U. Walther, *A localization algorithm for D-modules*, J. Symbolic Comput. 29 (2000) 721–728, doi:10.1006/jsco.1999.0398. Used in part 16 (steps 1 and 2) and run 28.

83. A. Leykin, H. Tsai, the `Dmodules` package of Macaulay2 (version 1.4.1.1, with Macaulay2 1.25.11; https://macaulay2.com). The independent integration at $`\eta=0`$ of part 16's checks.

84. Risa/Asir and the OpenXM `asir-contrib` package `nk_restriction` (http://www.openxm.org): a third implementation of the integration, used on the controls and the point of part 16.

85. P. S. Wang, M. J. T. Guy, J. H. Davenport, *P-adic reconstruction of rational numbers*, ACM SIGSAM Bull. 16(2) (1982) 2–3, doi:10.1145/1089292.1089293. The rational reconstruction used to lift part 16's kernel from three primes; the lift is then checked exactly, so the reconstruction needs no error bound.

86. M. Artin, A. Grothendieck, J.-L. Verdier, *Théorie des topos et cohomologie étale des schémas (SGA 4)*, tome 3, Lecture Notes in Math. 305, Springer (1973): proper base change (XII 5.1), the cohomological dimension of affine schemes (XIV 3.2), the local acyclicity of smooth morphisms (XV 2.1), invariance under extension of separably closed fields (XVI 1.6), the comparison with classical cohomology (XVI 4.1) and Poincaré duality (XVIII 3.2.5). Used in Proposition GR and Lemma E (GATE_6_PROOF, part 17).

87. Y. Yomdin, G. Comte, *Tame Geometry with Application in Smooth Analysis*, Lecture Notes in Math. 1834, Springer (2004). The Cauchy–Crofton formula and the uniform bound on the number of points cut out by affine planes in a globally subanalytic family, which give the uniform volume bound in step 5 of Proposition D (GATE_6_GLOBAL section 7).

88. M. Kashiwara, P. Schapira, *Sheaves on Manifolds*, Grundlehren der mathematischen Wissenschaften 292, Springer (1990), §2.6: proper base change, used in Lemma RB1 (GATE_6_GLOBAL section 7).

89. S. Łojasiewicz, *Triangulation of semi-analytic sets*, Ann. Scuola Norm. Sup. Pisa (3) 18 (1964) 449–474. With 90, the triangulations in Proposition RB.

90. H. Hironaka, *Triangulations of algebraic sets*, in *Algebraic Geometry (Arcata 1974)*, Proc. Sympos. Pure Math. 29, AMS (1975) 165–185.

91. W. Gong, Z. Nagy, D. E. Soper, *Direct numerical integration of one-loop Feynman diagrams for N-photon amplitudes*, Phys. Rev. D 79 (2009) 033005, arXiv:0812.3686. The contour deformation built from dilations about the vertices with non-negative coefficients, the idea Lemma TR (GATE_6_GLOBAL section 7) uses on the slice base.

92. J. Henn, P. Raman, *Positivity properties of scattering amplitudes*, arXiv:2407.05755 (2024). Complete monotonicity of amplitudes and Feynman integrals (REGULATOR_SPECTRUM).

93. S. Ditsch, J. M. Henn, P. Raman, *Approximating Feynman Integrals Using Complete Monotonicity and Stieltjes Properties*, arXiv:2512.18499 (2025). Feynman integrals as Stieltjes functions in a range of the dimension and the propagator powers (REGULATOR_SPECTRUM).

94. H. Brochet, M. Haensch, J. Henn, B. Hollering, P. Raman, Q. Yang, S. Zoia, *The Stieltjes Bootstrap for Feynman Integrals*, arXiv:2609.37536 (2026). The Stieltjes property in each kinematic variable, under a condition on the powers (REGULATOR_SPECTRUM). Items 92 to 94 were read in part only.

The figures and exports illustrate the geometry; no result depends on them.
The adapters in `external/` for the wider campaign (items 4 to 12) are
capability mappings, not tools used for the cusp calculation.
