"""Cusp Studio, the desktop window: the solver pages, the newer results, the n-dimensional explorer and the
render studio. Start it with `geocusp-studio` or `python -m geocusp.studio`; see docs/STUDIO.md."""


def main(argv=None) -> int:
    from .app import main as run

    return run(argv)
