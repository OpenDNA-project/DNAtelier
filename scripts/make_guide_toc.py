"""Rewrites the Contents of docs/guide/DNAtelier-guide.md from the headings of the file itself.

    .venv\\Scripts\\python.exe scripts/make_guide_toc.py

One line per part, per chapter and per section, each linked to its anchor, so a reader jumps straight to a
section instead of to the top of a chapter. Run it after any heading changes, then make_guide_html.py.
"""
import re
import sys
from pathlib import Path

GUIDE = Path(__file__).resolve().parent.parent / "docs" / "guide" / "DNAtelier-guide.md"
HEADING = re.compile(r'<a id="([^"]+)"></a>\n\n(#{1,2}) (.+)')


def contents(text):
    """The lines of the Contents block, from every anchored heading of the guide."""
    lines = []
    for anchor, level, title in HEADING.findall(text):
        if anchor.startswith(("part-", "annexes")):
            lines.append(f"\n**{title}**\n")
        elif level == "#":                                      # a chapter, or an annex
            number, _, name = title.partition(": ")
            lines.append(f"- **[{title}](#{anchor})**" if number.startswith("Annex")
                         else f"- **[{number.split()[-1]}. {name}](#{anchor})**")
        elif re.fullmatch(r"\d+\. (Good to know|From the command line)", title):
            continue                                            # (side panels of the page: not in the contents)
        else:                                                   # a section of the chapter above
            lines.append(f"    - [{title}](#{anchor})")   # (with its number, as in the text)
    return "\n".join(lines).strip()


def main():
    text = GUIDE.read_bytes().replace(b"\r\n", b"\n").decode("utf-8")
    block = re.search(r"## Contents\n\n(.*?)\n\n---\n", text, re.S)
    if not block:
        sys.exit("no Contents block in the guide")
    new = text.replace(block.group(1), contents(text), 1)
    GUIDE.write_bytes(new.replace("\n", "\r\n").encode("utf-8"))
    print(f"Contents: {len(contents(text).splitlines())} lines")


if __name__ == "__main__":
    main()
