"""Assemble the website (https://opendna-project.github.io/DNAtelier/) into one folder, ready for GitHub Pages.

The page and its CSS come from site/, the pictures from docs/images/ and the guide from docs/guide/DNAtelier-guide.html (published
unchanged as guide/index.html), so nothing is stored twice. Given a release's tag and file names, each download link of the page is
written to point at that release's file for its system; a system with no file stops the build, so the site never shows a dead button.
.github/workflows/site.yml runs it on every published release.

Preview (links left on the Releases page):   .venv\\Scripts\\python.exe scripts/build_site.py _site
As the workflow does:                        .venv\\Scripts\\python.exe scripts/build_site.py _site --tag v0.9.15 NAME...
"""
import argparse
import re
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REPO = "https://github.com/OpenDNA-project/DNAtelier"
# The end of each system's file name, as release.yml names them (docs/PUBLISHING.md section 8); macOS installs from the .dmg.
SYSTEMS = {"windows": ("Windows", "-setup.exe"), "mac-arm": ("macOS Apple Silicon", "-macos-arm64.dmg"),
           "mac-intel": ("macOS Intel", "-macos-x86_64.dmg"), "linux": ("Linux", "-linux-x86_64.AppImage")}


def build_site(out, tag=None, names=None):
    """Write the site into the folder `out` (emptied first). With `tag` and the release's file `names`, every download link points at
    that release's file for its system; ValueError names any system the release has no file for."""
    out = Path(out)
    page = (ROOT / "site" / "index.html").read_text(encoding="utf-8")
    if tag is not None:
        files = {}
        for key, (label, end) in SYSTEMS.items():
            found = [n for n in names if n.endswith(end)]
            if len(found) != 1:
                raise ValueError(f"release {tag}: {len(found)} files for {label} (ending in {end}), expected 1")
            files[key] = f"{REPO}/releases/download/{tag}/{found[0]}"
        page, count = re.subn(r'data-download="([\w-]+)" href="[^"]*"', lambda m: f'data-download="{m[1]}" href="{files[m[1]]}"', page)
        if count != len(SYSTEMS):
            raise ValueError(f"site/index.html has {count} download links, expected one per system ({len(SYSTEMS)})")
        page = page.replace('data-version>The latest version<', f"data-version>Version {tag.lstrip('vV')}<")
    if out.exists():
        shutil.rmtree(out)
    shutil.copytree(ROOT / "site", out)
    shutil.copytree(ROOT / "docs" / "images", out / "images")
    (out / "guide").mkdir()
    shutil.copy2(ROOT / "docs" / "guide" / "DNAtelier-guide.html", out / "guide" / "index.html")
    (out / "index.html").write_text(page, encoding="utf-8")
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("out", help="the folder to write the site into (emptied first)")
    parser.add_argument("--tag", help="the release's tag, e.g. v0.9.15")
    parser.add_argument("names", nargs="*", help="the release's file names")
    args = parser.parse_args()
    print(build_site(args.out, args.tag, args.names if args.tag else None))
