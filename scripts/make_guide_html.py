"""Build docs/guide/DNAtelier-guide.html (one page, pictures embedded, contents panel) from docs/guide/DNAtelier-guide.md.

Needs the `markdown` package. The Markdown file is the one source of the guide; the pictures come from scripts/make_guide_images.py.
Run: .venv\\Scripts\\python.exe scripts/make_guide_html.py
"""
import base64
import posixpath
import re
from pathlib import Path

import markdown

GUIDE = Path(__file__).resolve().parent.parent / "docs" / "guide"
REPO_FILES = "https://github.com/OpenDNA-project/DNAtelier/blob/main/"
CSS = """:root{--bg:#fff;--fg:#1d2330;--mut:#5b6575;--line:#d9dee7;--acc:#e0245e;--panel:#f5f7fa;--code:#eaeef4}
@media(prefers-color-scheme:dark){:root{--bg:#14171d;--fg:#e4e8ef;--mut:#9aa5b5;--line:#2c333f;--panel:#1b2029;--code:#262d39}}
html{scroll-behavior:smooth}body{margin:0;background:var(--bg);color:var(--fg);font:15px/1.55 system-ui,Segoe UI,sans-serif}
.wrap{display:grid;grid-template-columns:260px minmax(0,1fr);gap:32px;max-width:1400px;margin:0 auto;padding:24px 16px}
@media(max-width:900px){.wrap{grid-template-columns:minmax(0,1fr);padding-top:60px}nav{position:fixed!important;top:0!important;left:0;bottom:0;width:min(320px,85vw);max-height:none!important;z-index:2;border-radius:0;transform:translateX(-105%);transition:transform .2s;box-shadow:0 0 24px rgba(0,0,0,.25)}body.toc nav{transform:none}.toc-button{display:block!important}}
.toc-button{display:none;position:fixed;top:10px;left:10px;z-index:3;background:var(--panel);color:var(--fg);border:1px solid var(--line);border-radius:8px;padding:6px 12px;font:inherit;font-weight:600;cursor:pointer}
main img{max-width:100%;border:1px solid var(--line);border-radius:6px}
h1{font-size:26px;margin:1.6em 0 .3em}main>h1:first-child{margin-top:.2em}h2{font-size:19px;margin-top:1.6em;border-bottom:1px solid var(--line);padding-bottom:4px}h3{font-size:16px;margin:1.4em 0 .3em}
table{border-collapse:collapse;width:100%;font-size:13.5px;margin:.6em 0}th,td{border:1px solid var(--line);padding:5px 8px;vertical-align:top;text-align:left}th{background:var(--panel)}
pre{overflow-x:auto}table{display:block;overflow-x:auto}code{background:var(--code);padding:1px 5px;border-radius:4px;font-size:.92em}
blockquote{margin:1em 0;padding:.4em 1em;border-left:4px solid var(--acc);background:var(--panel);color:var(--mut)}
li{margin:.15em 0}hr{border:0;border-top:1px solid var(--line);margin:2.5em 0 0}a{color:var(--acc)}
nav{position:sticky;top:12px;align-self:start;max-height:calc(100vh - 24px);overflow:auto;background:var(--panel);border:1px solid var(--line);border-radius:8px;padding:6px 14px}
nav h2{margin-top:.4em;border:0}nav ol{padding-left:20px}nav li{margin:.3em 0}nav a{text-decoration:none;color:var(--fg)}nav a:hover{color:var(--acc)}
details.folded>summary{cursor:pointer;list-style:none}details.folded>summary::-webkit-details-marker{display:none}
details.folded>summary h1{display:inline-block;margin-bottom:0}details.folded>summary h1::before{content:"▸ ";color:var(--acc)}
details.folded[open]>summary h1::before{content:"▾ "}details.folded>summary .hint{display:block;color:var(--mut);margin:.2em 0 1em}
details.folded[open]>summary .hint{display:none}"""


def main():
    md = (GUIDE / "DNAtelier-guide.md").read_text(encoding="utf-8").replace("\r\n", "\n")
    m = re.search(r"## Contents\n\n(.*?)\n(?=\n---)", md, re.S)
    toc, body = m.group(0), md.replace(m.group(0), "")
    # on a narrow window the contents are a drawer the button opens, and a click on a heading closes it
    script = ("<button class=toc-button onclick=\"document.body.classList.toggle('toc')\">&#9776; Contents</button>"
              "<script>document.querySelector('nav').onclick=function(e){if(e.target.closest('a'))document.body.classList.remove('toc')}\n"
              # a link into the folded tutorial (the contents, Help > Tutorial, the website) unfolds it
              "function unfold(){var e=location.hash&&document.getElementById(decodeURIComponent(location.hash.slice(1)));"
              "var d=e&&e.closest('details');if(d&&!d.open){d.open=true;e.scrollIntoView()}}"
              "addEventListener('hashchange',unfold);unfold()</script>")
    conv = lambda t: markdown.markdown(t, extensions=["tables", "fenced_code"])
    html = (f"<!doctype html><meta charset=utf-8><meta name=viewport content='width=device-width,initial-scale=1'><title>DNAtelier guide</title>"
            f"<style>{CSS}</style><div class=wrap><nav>{conv(toc)}</nav><main>{conv(body)}</main></div>{script}")
    def embed(g):   # the pictures of the program (images/*.png) and the drawings (diagrams/*.svg) travel in the page
        path = GUIDE / g.group(1)
        kind = "svg+xml" if path.suffix == ".svg" else "png"
        return f'src="data:image/{kind};base64,' + base64.b64encode(path.read_bytes()).decode() + '"'

    # the tutorial starts folded under its title, so a reader who has done it scrolls past one line
    html, folded = re.subn(r'<p><a id="chapter-0"></a></p>\n(<h1>.*?</h1>)(.*?)(?=<hr />\n<p><a id="part-1">)',
                           r'<details class=folded><summary><a id="chapter-0"></a>\1'
                           r'<span class=hint>About 25 minutes: click to open the tutorial.</span></summary>\2</details>\n', html, count=1, flags=re.S)
    assert folded, "the tutorial (chapter 0, then Part 1) was not found in the guide"
    html = re.sub(r'src="((?:images|diagrams)/[^"]+)"', embed, html)
    # a link to a file of the repository (../AGENT_GUIDE.md) opens it on GitHub: the page is read from the program's folder and the website
    html = re.sub(r'href="(?!#|[a-z]+:)([^"]+)"',
                  lambda g: f'href="{REPO_FILES}{posixpath.normpath("docs/guide/" + g.group(1))}"', html)
    ids = set(re.findall(r'id="([^"]+)"', html))
    missing = sorted({t for t in re.findall(r'href="#([^"]+)"', html) if t not in ids})
    (GUIDE / "DNAtelier-guide.html").write_text(html, encoding="utf-8")
    print(f"DNAtelier-guide.html: {len(ids)} anchors, {len(missing)} links without a target", missing[:10])


if __name__ == "__main__":
    main()
