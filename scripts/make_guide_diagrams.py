"""Draws the guide's diagrams (docs/guide/diagrams/*.mmd -> *.svg) with Mermaid.

    .venv\\Scripts\\python.exe scripts/make_guide_diagrams.py          every diagram
    .venv\\Scripts\\python.exe scripts/make_guide_diagrams.py d1 d4    only these

Needs Node (`npx` on the PATH); the first run downloads @mermaid-js/mermaid-cli, which takes a minute. The pictures
of the real program come from make_guide_images.py instead: this one is only for the drawings that explain a system.
The SVGs are committed, so neither Node nor this script is needed to read or build the guide.
"""
import json
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent / "docs" / "guide" / "diagrams"
# Light boxes with dark text read on a light or a dark page; only the arrows take a colour of their own.
CONFIG = {"theme": "base", "themeVariables": {
    "lineColor": "#8a93a3", "primaryTextColor": "#1d2330", "fontSize": "14px",
    "fontFamily": "system-ui, Segoe UI, sans-serif"}}


def main(only=()):
    sources = sorted(p for p in HERE.glob("*.mmd") if not only or any(p.name.startswith(o) for o in only))
    if not sources:
        sys.exit(f"no .mmd in {HERE}" + (f" starting with {', '.join(only)}" if only else ""))
    with tempfile.TemporaryDirectory() as tmp:
        config = Path(tmp) / "mermaid.json"
        config.write_text(json.dumps(CONFIG), encoding="utf-8")
        for src in sources:
            out = src.with_suffix(".svg")
            # shell=True only on Windows, where npx is a .cmd shim; on POSIX it would swallow every argument
            run = subprocess.run(["npx", "-y", "@mermaid-js/mermaid-cli@11", "-i", str(src), "-o", str(out),
                                  "-b", "transparent", "-c", str(config)],
                                 shell=sys.platform == "win32", capture_output=True, text=True)
            if run.returncode or not out.exists():
                sys.exit(f"{src.name}: mermaid failed\n{run.stderr[-2000:]}")
            print(f"{out.name}: {out.stat().st_size // 1024} kB")


if __name__ == "__main__":
    main(sys.argv[1:])
