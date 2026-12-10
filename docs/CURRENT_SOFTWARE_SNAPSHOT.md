# Software snapshot

The versions with which the current results were produced and the full test
suite was run (December 2026). Nothing is pinned to these versions;
`requirements-core.txt` and `pyproject.toml` give the minimum versions.

| Python packages | Version |
| --- | --- |
| Python | 3.14.4 |
| NumPy | 2.5.4 |
| SciPy | 1.18.1 |
| SymPy | 1.14.0 |
| mpmath | 1.3.0 |
| Matplotlib | 3.11.2 |
| python-flint | 0.9.0 |
| JAX | 0.12.0.1 |
| VTK | 9.7.2 |
| Pillow | 13.0.0 |
| Plotly | 7.1.0 |
| pandas | 3.1.1 |
| pytest | 9.2.0 |

| Outside programs | Version | Where it was used |
| --- | --- | --- |
| pySecDec | 1.6.6 | `external/pysecdec` (its own environment) |
| passagemath (Sage) | 10.8.14 | `external/sage/twisted_cohomology.py` (its own environment) |
| Singular | 4.4.1 | `external/singular` (Lemma C), from the passagemath-singular wheel |
| ParaView | 6.0.1 | renders; needs `--no-mpi` with pvbatch |
| Blender | 5.3.0 | renders |
| SALOME | 9.16.0 | CAD export |
| FreeCAD | 26.3.0 | CAD export |
| Gmsh | 4.14.0 | surface meshes |

`geocusp-render tools` prints the programs and versions found on any machine.
