"""Add Cusp Studio to the desktop's application menu (Linux, freedesktop .desktop file).

Writes ~/.local/share/applications/geocusp-studio.desktop, pointing at this checkout and at the Python that runs this
script. Run it again after moving the checkout. Remove the file to undo."""
from __future__ import annotations

import os
import shlex
import sys
from pathlib import Path


def main() -> int:
    repo = Path(__file__).resolve().parents[1]
    target = Path(os.environ.get("XDG_DATA_HOME") or Path.home() / ".local" / "share") / "applications"
    target.mkdir(parents=True, exist_ok=True)
    command = f"env PYTHONPATH={shlex.quote(str(repo / 'src'))} {shlex.quote(sys.executable)} -m geocusp.studio"
    entry = target / "geocusp-studio.desktop"
    entry.write_text("\n".join([
        "[Desktop Entry]", "Type=Application", "Name=Cusp Studio",
        "Comment=Light-like Wilson loop, cusp anomalous dimension: solvers, explorer and renders",
        f"Exec={command}", f"Path={repo}", "Terminal=false", "Categories=Science;Math;Education;", ""]))
    entry.chmod(0o755)
    print(f"wrote {entry}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
