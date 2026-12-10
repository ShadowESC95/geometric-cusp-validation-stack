"""geocusp-render: draw the figures with matplotlib, VTK, ParaView or Blender, or export them to SALOME or FreeCAD.

    geocusp-render list                         scenes and backends, with what is available here
    geocusp-render tools                        the external programs found, with versions
    geocusp-render square --backend blender     one scene with one or more backends
    geocusp-render fan --set kind=first-attempt --backend paraview --backend matplotlib
    geocusp-render all --backend matplotlib     every scene
"""
from __future__ import annotations

import argparse
import json
import sys

from .api import BACKENDS, RenderOptions, available_backends, default_output_dir, render
from .scenes import SCENES
from .tools import package_status, tool_status


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(prog="geocusp-render", description=__doc__.splitlines()[0],
                                     formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    parser.add_argument("target", help="a scene (" + ", ".join(SCENES) + "), 'all', 'list' or 'tools'")
    parser.add_argument("--backend", action="append", choices=tuple(BACKENDS),
                        help="repeat for several (default: matplotlib)")
    parser.add_argument("--out", default=None, help="output folder (default: ~/geocusp-renders)")
    parser.add_argument("--set", action="append", default=[], metavar="NAME=VALUE", help="a scene parameter")
    parser.add_argument("--width", type=int, default=1600)
    parser.add_argument("--height", type=int, default=1200)
    parser.add_argument("--samples", type=int, default=48, help="Blender: Cycles samples")
    parser.add_argument("--azimuth", type=float, default=None)
    parser.add_argument("--elevation", type=float, default=None)
    parser.add_argument("--zoom", type=float, default=1.0)
    parser.add_argument("--transparent", action="store_true")
    parser.add_argument("--no-labels", action="store_true")
    parser.add_argument("--gmsh", action="store_true", help="CAD: also mesh the STEP surface with Gmsh")
    parser.add_argument("--json", action="store_true", help="print results as JSON")
    args = parser.parse_args(argv)

    if args.target == "list":
        avail = available_backends()
        print("Scenes:")
        for key, spec in SCENES.items():
            print(f"  {key:11s} {spec.title}{'  (2D, matplotlib only)' if spec.two_d else ''}")
            for p in spec.params:
                print(f"      --set {p.name}=...   {p.label} (default {p.default})")
        print("Backends:")
        for key, (name, kind, note) in BACKENDS.items():
            ok, why = avail[key]
            print(f"  {key:11s} {name:24s} {'available' if ok else 'missing: ' + why}  [{kind}] {note}")
        return 0
    if args.target == "tools":
        rows = [t.to_dict() for t in tool_status()]
        if args.json:
            print(json.dumps({"tools": rows, "packages": package_status()}, indent=1))
            return 0
        for t in tool_status():
            print(f"  {t.name:22s} {t.status:22s} {t.version or '':12s} {t.shown_path()}")
        for p in package_status():
            print(f"  {p['package']:22s} {'installed' if p['installed'] else 'missing':22s} {p['version'] or '':12s} "
                  f"{p['purpose']}")
        return 0
    targets = list(SCENES) if args.target == "all" else [args.target]
    for t in targets:
        if t not in SCENES:
            parser.error(f"unknown scene {t!r}")
    params = dict(item.split("=", 1) for item in args.set)
    options = RenderOptions(width=args.width, height=args.height, samples=args.samples, azimuth=args.azimuth,
                            elevation=args.elevation, zoom=args.zoom, transparent=args.transparent,
                            labels=not args.no_labels, gmsh=args.gmsh)
    outdir = args.out or default_output_dir()
    results, failed = [], 0
    for key in targets:
        for backend in args.backend or ["matplotlib"]:
            if SCENES[key].two_d and backend not in ("matplotlib", "plotly"):
                continue
            result = render(key, backend, outdir, options, {k: v for k, v in params.items()
                                                            if k in {p.name for p in SCENES[key].params}})
            results.append(result)
            failed += not result["ok"]
            if not args.json:
                print(f"{key:11s} {backend:11s} {'ok' if result['ok'] else 'FAILED':7s} {result['seconds']:6.1f}s  "
                      f"{result['message']}")
                for f in result["files"]:
                    print(f"      {f}")
    if args.json:
        print(json.dumps(results, indent=1, default=str))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
