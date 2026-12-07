"""Build docs/guide/DNAtelier-guide.html (one page, pictures embedded, contents panel) from docs/guide/DNAtelier-guide.md.

Needs the `markdown` package. The Markdown file is the one source of the guide; the pictures come from scripts/make_guide_images.py.
Run: .venv\\Scripts\\python.exe scripts/make_guide_html.py
"""
import base64
import re
from pathlib import Path

import markdown

GUIDE = Path(__file__).resolve().parent.parent / "docs" / "guide"
CSS = """:root{--bg:#fff;--fg:#1d2330;--mut:#5b6575;--line:#d9dee7;--acc:#e0245e;--panel:#f5f7fa;--code:#eaeef4}
@media(prefers-color-scheme:dark){:root{--bg:#14171d;--fg:#e4e8ef;--mut:#9aa5b5;--line:#2c333f;--panel:#1b2029;--code:#262d39}}
html{scroll-behavior:smooth}body{margin:0;background:var(--bg);color:var(--fg);font:15px/1.55 system-ui,Segoe UI,sans-serif}
.wrap{display:grid;grid-template-columns:260px minmax(0,1fr);gap:32px;max-width:1400px;margin:0 auto;padding:24px 16px}
@media(max-width:900px){.wrap{grid-template-columns:1fr}nav{position:static!important;max-height:none!important}}
main img{max-width:100%;border:1px solid var(--line);border-radius:6px}
h1{font-size:26px;margin:1.6em 0 .3em}main>h1:first-child{margin-top:.2em}h2{font-size:19px;margin-top:1.6em;border-bottom:1px solid var(--line);padding-bottom:4px}h3{font-size:16px;margin:1.4em 0 .3em}
table{border-collapse:collapse;width:100%;font-size:13.5px;margin:.6em 0}th,td{border:1px solid var(--line);padding:5px 8px;vertical-align:top;text-align:left}th{background:var(--panel)}
code{background:var(--code);padding:1px 5px;border-radius:4px;font-size:.92em}
blockquote{margin:1em 0;padding:.4em 1em;border-left:4px solid var(--acc);background:var(--panel);color:var(--mut)}
li{margin:.15em 0}hr{border:0;border-top:1px solid var(--line);margin:2.5em 0 0}a{color:var(--acc)}
nav{position:sticky;top:12px;align-self:start;max-height:calc(100vh - 24px);overflow:auto;background:var(--panel);border:1px solid var(--line);border-radius:8px;padding:6px 14px}
nav h2{margin-top:.4em;border:0}nav ol{padding-left:20px}nav li{margin:.3em 0}nav a{text-decoration:none;color:var(--fg)}nav a:hover{color:var(--acc)}"""


def main():
    md = (GUIDE / "DNAtelier-guide.md").read_text(encoding="utf-8").replace("\r\n", "\n")
    m = re.search(r"## Contents\n\n(.*?)\n(?=\n---)", md, re.S)
    toc, body = m.group(0), md.replace(m.group(0), "")
    conv = lambda t: markdown.markdown(t, extensions=["tables", "fenced_code"])
    html = (f"<!doctype html><meta charset=utf-8><meta name=viewport content='width=device-width,initial-scale=1'><title>DNAtelier guide</title>"
            f"<style>{CSS}</style><div class=wrap><nav>{conv(toc)}</nav><main>{conv(body)}</main></div>")
    def embed(g):   # the pictures of the program (images/*.png) and the drawings (diagrams/*.svg) travel in the page
        path = GUIDE / g.group(1)
        kind = "svg+xml" if path.suffix == ".svg" else "png"
        return f'src="data:image/{kind};base64,' + base64.b64encode(path.read_bytes()).decode() + '"'

    html = re.sub(r'src="((?:images|diagrams)/[^"]+)"', embed, html)
    ids = set(re.findall(r'id="([^"]+)"', html))
    missing = sorted({t for t in re.findall(r'href="#([^"]+)"', html) if t not in ids})
    (GUIDE / "DNAtelier-guide.html").write_text(html, encoding="utf-8")
    print(f"DNAtelier-guide.html: {len(ids)} anchors, {len(missing)} links without a target", missing[:10])


if __name__ == "__main__":
    main()
