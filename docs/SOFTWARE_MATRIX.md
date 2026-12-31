# Software matrix

What each piece of software does in this repository, and how much depends on
it. "Core" means the results depend on it; "check" means it confirms a result
obtained otherwise; "figures" and "export" mean it draws or exports geometry
and proves nothing.

| Software | Role | Used for |
| --- | --- | --- |
| NumPy, SciPy | core | arrays, quadrature, special functions, root finding |
| SymPy | core | exact algebra: charts, residues, blow-ups, fans, the normal-crossings checks |
| mpmath | core | arbitrary precision (contours where float64 fails, up to 150 digits; the Mellin–Barnes forms; the timelike edge pieces) and interval arithmetic (`mpmath.iv`) for the certificate and the phase bound |
| python-flint (Arb) | core for Proposition CH, otherwise check | the certified conditions on the radii of Proposition CH (`geocusp.chain_radii`), which its proof uses; as a check, rigorous ball enclosures of the Mellin–Barnes values (radius below 1e-24), the second evaluation of every box of the certificate and the phase bound (`arb_interval`), and exact linear algebra in the $`D`$-module integration |
| JAX | check | automatic differentiation of the contour's Jacobian, against finite differences |
| pySecDec | check | the regulated box by sector decomposition, compared with the proved expansion, and Lemma E1 for unequal edge exponents (`external/pysecdec`) |
| Julia, HomotopyContinuation.jl | check | the number of critical points on the Baikov complement at 16 values of $`t/s`$ (`external/julia`) |
| Sage (passagemath) | check | the twisted cohomology of the resolved cusp-local model (`external/sage`) |
| Singular | check | 14 tests (BENCHMARK_VALIDATION lists them): the normal-crossings resolution of the boundary of the complement, Lemma C; the crossings of $`\beta=0`$ for Corollary D; good reduction; Gröbner bases of the $`D`$-module integration; maximum-likelihood degrees (`external/singular`) |
| Macaulay2 | check | the Euler characteristics of the resolved boundary (`external/macaulay2/euler_strata.m2`; one test) |
| Matplotlib | figures | every figure in `docs/figures`, the window's plots, the default renderer |
| VTK (Python) | figures | renders inside the Python process; reading back the VTK files in the tests |
| Plotly | figures | interactive HTML versions of the scenes and of the figures in `docs/figures` (rotate, zoom, values on hover) |
| ParaView | figures | scientific renders, ParaView states, contours of the explorer's slices |
| Blender | figures | photorealistic renders and `.blend` files |
| SALOME, FreeCAD | export | the scenes as exact solids: STEP, BREP, STL, a study or document |
| Gmsh | export | a surface mesh of an exported STEP |
| Tk | interface | the desktop windows |
| OpenFOAM, Elmer, Code_Saturne, FDS | none | detected and listed; not used (these integrals are not flow, structural or fire problems) |

No software is used to make a result come out: every check has a criterion
written before it is run, and failures are recorded in the documents.

## The wider campaign

The older sandboxes (see ARCHITECTURE) come with templates for FEniCSx,
Firedrake, deal.II, FiPy, COMSOL, Meep, Kwant, QuTiP, OpenFOAM, VASP, Geant4,
FORM, Cadabra and xAct in `external/`, and one early script each for Macaulay2,
Singular and Sage (`cusp_ideal.*`, `cusp_ideal_audit.sage`). They are not used for
the cusp calculation, and none is exercised by the tests. The other scripts in the
`macaulay2`, `singular` and `sage` folders are used, as listed above.
