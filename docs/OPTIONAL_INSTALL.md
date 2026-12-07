# Optional installation

The core needs only `requirements-core.txt` (NumPy, SciPy, SymPy, mpmath,
Matplotlib, pandas, pytest). Everything below is optional: the code detects
what is present, and the tests that need a missing piece are skipped.

## Python packages

| Extra | Command | Adds |
| --- | --- | --- |
| rigorous | `pip install -e '.[rigorous]'` | python-flint: Arb enclosures of the Mellin–Barnes values (two tests) |
| accel | `pip install -e '.[accel]'` | JAX: the automatic-differentiation check of the contour's Jacobian (one test) |
| render | `pip install -e '.[render]'` | VTK and Pillow: in-process renders and sharper image previews in the window |
| everything | `pip install -r requirements-optional.txt` | all of the above and the notebook and plotting packages of the wider campaign |

The desktop window needs Python's Tk, which comes from the operating system
(`sudo apt install python3-tk` on Debian and Ubuntu; it is included in the
python.org installers and in conda's `tk`).

## Outside checks

- **pySecDec**: in its own environment; see `external/pysecdec/README.md`.
- **Sage**: through passagemath, in its own environment; the command is at
  the top of `external/sage/twisted_cohomology.py`.

## Programs for figures and geometry

Blender, ParaView, SALOME, FreeCAD and Gmsh are found automatically on the
`PATH` or in the usual install folders. To point at a particular
installation, set an environment variable or use the *Programs and packages*
page of Cusp Studio:

```bash
export GEOCUSP_BLENDER=/path/to/blender
export GEOCUSP_PVBATCH=/path/to/pvbatch
export GEOCUSP_SALOME=/path/to/SALOME-9.16.0/salome
export GEOCUSP_FREECAD=/path/to/FreeCAD.AppImage      # or freecadcmd
export GEOCUSP_GMSH=/path/to/gmsh
```

`geocusp-render tools` (or `make tools`) reports what was found. See
[STUDIO](STUDIO.md).

## The wider campaign

For the older sandboxes: FEniCSx, Firedrake and PETSc through the
installation your site recommends; `pip install qutip kwant fipy`; and the
native tools (`form`, `sage`, `M2`, `Singular`, `cadabra2`, `comsol`,
`vasp_std`, OpenFOAM's solvers) on the `PATH`. `scripts/backend_report.py`
reports which of them are present. None is needed for the cusp calculation.
