# Architecture

How the code in `src/geocusp` is organised, and which parts depend on which.
Python is the only language of the core; outside programs are called as
separate processes and never imported.

## The core: from geometry to the cusp coefficient

```text
  twistor charts, brackets, canonical forms          residue.py, twistor.py, negative_geometry.py
                     |
                     v
  weights F(z) and the unit-circle rule M[F]         benchmark.py, contours.py, hpl.py, hpl_exact.py
                     |
        +------------+-------------------------------+
        |                                            |
        v                                            v
  Lorentzian position space                    the regulated integral
  edge chain, slab, edge pieces,               explicit contour and certificate,
  keyholes, timelike kinematics,               Mellin-Barnes, phase bound,
  the quarter-strip rule                       interval arithmetic, Arb
  lorentzian_cusp.py, lorentzian_edges.py,     feynman_contour.py, schwinger.py,
  cusp_local.py                                certificate_iv.py, scaled_limit.py,
        |                                      phase_bound.py, phase_bound_iv.py,
        |                                      contour_mp.py, contour_integral.py,
        |                                      rigorous.py, coulomb.py, arb_interval.py
        +------------+-------------------------------+
                     |
                     v
  the two integration cycles                         contour_homology.py, twisted_cycle.py,
  (contour -> keyhole chain -> tubes over the         twisted_basis.py, pinch_regions.py,
  geometric cycle; resolutions; the global space;     singular_checks.py, chain_tameness.py,
  the timelike end field; the cohomology at           blowup_regularisation.py, timelike_end_field.py,
  eta = 0)                                            dmodule_integration.py, good_reduction.py
```

Every arrow is an import: a module of the core uses only modules above it (checked with a script over
the import statements). The
documents in `docs/` follow the same order: GATE_6_CLOSURE and
CUSP_LOCAL_MODEL for position space, GATE_6_CONTOUR, GATE_6_PHASE and
GATE_6_BOUNDS for the regulated integral, GATE_6_GLOBAL and GATE_6_PROOF for
the cycles.

## Interfaces

| Module | What it is |
| --- | --- |
| `solver.py` | The command line (`geocusp-solver`): the functionals of a weight, the edge chain, the contour, the certificate, the box, the position-space checks, and the checks of the chain-level steps (`branches`, `basis`, `margins`, `lift`, `boundary`) |
| `solver_gui.py` | The original desktop window (`geocusp-solver gui`) |
| `studio/` | Cusp Studio (`geocusp-studio`): the original pages, pages for the newer results, the n-dimensional explorer (`fields.py`, `explorer.py`), the render studio. Computations run in `python -m geocusp.studio.worker`, renders in threads; `jobs.py` runs both |
| `render/` | Scenes built from the repository's objects (`scenes.py`), drawn by matplotlib, VTK, ParaView or Blender, written as interactive HTML by Plotly, or exported as exact solids by SALOME or FreeCAD (`api.py` dispatches; `tools.py` finds the programs). `geocusp-render` is its command line |

The window and the render command call the core; the core does not import
them. One exception goes the other way: `twisted_cycle.py` takes two
numerical helpers, `sinc` and `log_moment`, from `solver.py`.

## Outside programs

| Program | Used for | How it is called |
| --- | --- | --- |
| pySecDec | the regulated box by sector decomposition (an outside check) | by hand, `external/pysecdec/` |
| Sage (passagemath) | the twisted cohomology of the resolved cusp-local model | by hand, `external/sage/` |
| python-flint (Arb) | rigorous enclosures of the Mellin–Barnes values | imported by `rigorous.py` when installed |
| ParaView (pvbatch) | renders, and contours of explorer slices | `pvbatch --no-mpi --force-offscreen-rendering script.py` |
| Blender | renders (Cycles) | `blender -b --factory-startup --python script.py` |
| SALOME | exact solids (GEOM) | `salome -t script.py` |
| FreeCAD | exact solids (Part) | `freecadcmd script.py` |
| Gmsh | a surface mesh of an exported STEP | `gmsh file.step -2` |

Each external script reads a JSON description of the scene written by
`render/`, so the programs share no code with the package and draw the same
objects.

## The wider campaign

The repository began as a programme linking a matrix model, emergent
geometry, the amplituhedron and an entropy source. Those parts are separate
sandboxes with no derived link to the cusp calculation or to each other:
`matrix_model.py`, `continuum.py`, `amplituhedron.py`,
`amplituhedron_sim.py`, `positive_grassmannian.py`, `pushforward.py`,
`quantum.py`, `physics_maps.py`, `linking.py`, `cusp_paths.py`,
`experiments.py`, `qmc.py`, the `*_bridge.py` adapters and their command
lines. The adapters in `external/` for FEniCSx, Firedrake, deal.II, FiPy,
COMSOL, Meep, Kwant, QuTiP, OpenFOAM, VASP, Geant4, FORM, Cadabra and xAct
are short templates; none bears on the cusp integral and none is exercised
by the tests. (Singular, Macaulay2, Sage, pySecDec, Julia and Arb are used:
see SOFTWARE_MATRIX.) `make full` runs that campaign.
