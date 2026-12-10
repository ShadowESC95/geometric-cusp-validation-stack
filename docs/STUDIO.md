# Cusp Studio and the render command

Cusp Studio is the desktop window of this repository. It gathers the solver
pages, the pages for the newer results, an n-dimensional explorer and a
render studio. Every number it shows is computed on your machine by the
`geocusp` package; there is no server and no network access.

`geocusp-render` draws the same figures from a terminal.

## Starting it

| How | Command |
| --- | --- |
| From the repository | `PYTHONPATH=src python -m geocusp.studio` (or `make studio`) |
| After `pip install -e .` | `geocusp-studio` |
| Through the solver command | `geocusp-solver studio` |
| Open a given page first | `geocusp-studio --page explorer` (`--list-pages` lists them) |
| Add it to the application menu (Linux) | `make desktop-entry` |

It needs Python's Tk (`python3-tk` on Debian and Ubuntu) and Matplotlib.
Pillow gives sharper image previews; the `vtk` package adds an in-process
VTK renderer, and Plotly interactive HTML pages. All three are in the `render`
extra: `pip install -e '.[render]'`.
The original solver window is still available as `geocusp-solver gui`.

## The window

A list of pages on the left, the page on the right, a log underneath and a
status bar at the bottom.

| Key | Action |
| --- | --- |
| Ctrl+R | run the page's main computation |
| Esc | cancel the page's running jobs |
| Ctrl+S | save the page's figure (PNG, SVG or PDF) |
| Ctrl+E | export the page's results as JSON |
| Ctrl+= and Ctrl+- | larger and smaller text |
| F12 | show or hide the log |

Long computations run in a separate process, `python -m geocusp.studio.worker`.
Cancel stops that process; renders are stopped through their program's own
process group. The window stays responsive throughout. Settings (window size,
last page, text size, theme, output folder, program paths) are saved in
`~/.config/geocusp/studio.json`, outside the repository.

## The pages

| Section | Page | What it does |
| --- | --- | --- |
| Functionals and the edge | Functional solver | The unit-circle mean M[F], Γ^(L) = −4M/L and the other functionals for a weight you build (original page) |
| | Lorentzian edge chain | The collinear coefficient at a point of a null line, and its jump across the edge (original page) |
| | Quarter-strip rule | Place poles of f(L) = 1/(L − L*); the figure shows the strip, the two lips, the paths of the one-sided limits and the regions R1, R2; Compute checks the rule by quadrature, pole by pole |
| Double pole and regulators | Double pole, three ways | ε² s t I_η[z^p] by Feynman parameters, Mellin–Barnes and the continued form (with an Arb enclosure if python-flint is installed), a scan in η, the uniformity over squares (Theorem U) and the single pole |
| | Coulomb mass | Direct quadrature of the massive box against the expansion in log M², and the remainder |
| | Timelike with a mass | Wrong-order coincidences at the chords against the rotation ν, with the threshold ν* |
| Spaces, 1D to nD | n-dimensional explorer | See below |
| | Integration contour, Position space | The contour survey, certificate and position-space checks (original pages) |
| Geometry and cycles | Fans and the global space | The edge fans, the earlier cusp fans, the global octahedral space and its failed first attempt; exact reports (smoothness, normal crossings, log poles, symmetry), the ray table, Lemma N and the line junctions |
| | Cycles and orientation | Torus degrees, the sign against example 36, the lifted periods for weights with branches (near end and far-end corners), the far-end chart dictionary, the transverse segment of Lemma P, the Singular checks of Lemma C, the twisted cohomology in Baikov variables |
| Earlier programme | CD weight, Rim collision explorer | The regulated-cap programme of GATE_6_PROOF sections 2 to 5 (original pages) |
| Figures and programs | Render studio | See below |
| | Programs and packages | Which programs and Python packages this machine has, their versions, what each is used for here; set or clear a program's path; test a program on a small scene |
| Status | Where the theorem stands | The ledger of GATE_6_PROOF section 6, read from the document itself |

## The n-dimensional explorer

Pick a space and a function on it, then look at it four ways.

**Spaces.**

| Space | Coordinates | Shows |
| --- | --- | --- |
| Position space (4D) | adapted to the square: t, x, y in its span and u along the normal; or Minkowski x^0..x^3 | log10 of the integrand, log10 \|z\|, z, or the integrand with \|z\|^p |
| Cusp-local model (3D) | α, β, ρ (s = −1) | the reduced form, log10 \|z\| or z |
| Twistor chart, real slice (4D) | a, d, Re b, Im b, with c = −b̄ | z, log10 \|z\|, or the form |
| Your own function (1D to 8D) | x1..xn | any expression built from numpy functions |

In the adapted coordinates the squared interval is t² − x² − y² − u², so the
light cones appear at 45° and the slice u = 0 is the span of the square.

**Zero sets.** The light cones of the cusps, the cap z = −1 and z = 1, drawn as
level curves (or as curves on the three planes in 3D). Tick them on or off.

**Views.**

- *1D line*: the function along one coordinate through the point, with every
  root of the drawn zero sets on that line (found by sign changes and
  bisection; a root where a function only touches zero is not found).
- *2D slice*: a colour map over two coordinates with the zero sets on top.
  Click to move the point there.
- *3D slices*: three orthogonal planes through the point, coloured by the
  function, with the zero sets drawn on each plane.
- *4D rotation*: objects of R⁴ rotated in the six coordinate planes and
  projected to 3D (perspective or orthographic): the fans at a cusp (rays on
  the unit sphere, joined when they share a cone), the hypersimplex Δ(2,4),
  the light-like square in Minkowski space, a tesseract for reference.

**Point.** One slider per coordinate; the slice passes through the point.
Zoom narrows or widens the window around it.

**Solving.**

- *Roots along the line* switches to the 1D view.
- *Newton solve*: choose k equations (zero sets) and k unknown coordinates;
  a damped Newton iteration with a finite-difference Jacobian starts from the
  point, holding the other coordinates fixed. On success the point moves to
  the solution. Example: the cones of x1 and x2, unknowns t and x, finds
  where the two cones meet in that plane.

**ParaView.** *Export slice to VTK* writes a `.vti` file (the function and
every zero-set function on the grid) into `explorer/` under the output folder.
*Contour in ParaView* also contours each zero set at 0 with pvbatch, saves an
image and a `.pvsm` state, and opens the image.

## The render studio

Pick a scene, set its parameters, pick a program, render.

| Scene | What it shows |
| --- | --- |
| Light-like square and light cones | The four cusps in their 3D span with their light cones; each null edge is where the cones of its two endpoints touch |
| Octahedron of strata | The six fixed points, twelve null lines and eight planes of G(2,4) that the global resolved space blows up; the real structure is the reflection through the equator |
| Fan at a cusp | The cones of the resolution cut by a simplex: 28 tetrahedra for the global space, coloured by the side of the tie hyperplane (the first attempt shows its 4 crossing cones) |
| Capped cycle | The (z, θ) part of example 36's cycle: a pinched torus whose circle collapses at z = −1, coloured by Im z^p, which jumps exactly there |
| Quarter-strip rule (2D) | The L-plane figure of the quarter-strip page (matplotlib or Plotly) |

| Program | Gives | Notes |
| --- | --- | --- |
| Matplotlib | PNG, SVG or PDF | always available; quick |
| VTK in this process | PNG | needs the `vtk` package and an OpenGL context |
| Plotly | an interactive HTML page | rotate, zoom and hover in a browser; legend entries switch groups on and off; the camera button saves a PNG. The page embeds plotly.js, so it opens without a network connection |
| ParaView | PNG and a `.pvsm` state | runs `pvbatch --no-mpi --force-offscreen-rendering` (without `--no-mpi` an MPI build can hang at start) |
| Blender | PNG (Cycles, CPU) and a `.blend` file | samples set the quality; colours are converted to Blender's linear space; image metadata (file names, host) is switched off |
| SALOME | STEP, BREP, STL and a study (`.hdf`) | runs `salome -t`; exact solids from GEOM |
| FreeCAD | STEP, BREP, STL and an `.FCStd` document | runs `freecadcmd` (an AppImage is called as `FreeCAD.AppImage freecadcmd`) |

The CAD exports use exact solids: a light cone is the conical face of a cone
with its apex at the cusp (a surface, not a solid), the edges are thin
cylinders, the octahedron is a closed solid, the fan cells are tetrahedra.
The capped cycle is a triangle mesh, exported by FreeCAD only. After a CAD
export the STL is read back and drawn as a preview; *Also mesh the STEP with
Gmsh* adds a surface mesh.

*Open in the program* opens the `.pvsm` in ParaView, the `.blend` in Blender,
the `.FCStd` in FreeCAD or the Plotly page in the browser. Output goes to `~/geocusp-renders` unless you choose
another folder. Every render writes the scene as `<scene>-scene.json`; the
ParaView, Blender, SALOME and FreeCAD renders also keep the files they read,
the script they ran and its log in a `<scene>-<program>-data` folder beside
the result.

## The render command

```bash
geocusp-render list                                   # scenes, their parameters, and the programs available here
geocusp-render tools                                  # programs found, versions, paths; --json for a machine-readable list
geocusp-render octahedron --backend blender --samples 96
geocusp-render fan --set kind=first-attempt --backend paraview --backend matplotlib
geocusp-render square --set region=-+ --set angle=2.3 --backend freecad --gmsh
geocusp-render all --backend matplotlib --out figures/renders
geocusp-render all --backend plotly                   # interactive HTML pages
```

From the repository use `PYTHONPATH=src python -m geocusp.render ...`;
`make renders` draws every scene with matplotlib, ParaView and Blender.

## Finding the programs

Each program is looked up in this order:

1. an environment variable: `GEOCUSP_BLENDER`, `GEOCUSP_PVBATCH`, `GEOCUSP_SALOME`, `GEOCUSP_FREECAD`, `GEOCUSP_GMSH`;
2. a path set on the *Programs and packages* page;
3. the `PATH`;
4. the usual install folders: `~/opt/blender-*`, `~/opt/ParaView-*`,
   `~/opt/SALOME-*`, `~/Applications/FreeCAD*.AppImage`, and the matching
   folders under `/opt`.

OpenFOAM, Elmer, Code_Saturne and FDS (with Smokeview) are detected and listed
but not used: the integrals here are complex contour integrals and algebraic
geometry, not flow, structural or fire problems.

## Tests

`tests/test_render.py` checks the geometry of the scenes, the file formats and
the generated scripts, draws every scene with matplotlib, and runs each
installed external program on a small scene (skipped where a program is not
installed). `tests/test_studio.py` checks the explorer's fields, roots, Newton
solver, rotations and VTK output, runs the worker, and builds every page of
the window (skipped without a display).
