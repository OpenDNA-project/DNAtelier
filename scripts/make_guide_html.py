"""Build docs/guide/DNAtelier-guide.html (one page, pictures embedded, contents panel) from docs/guide/DNAtelier-guide.md.

Needs the `markdown` package. The Markdown file is the one source of the guide; the pictures come from scripts/make_guide_images.py.
Run: .venv\\Scripts\\python.exe scripts/make_guide_html.py
"""
import base64
import posixpath
import re
import struct
from pathlib import Path
from types import SimpleNamespace

import markdown

GUIDE = Path(__file__).resolve().parent.parent / "docs" / "guide"
REPO_FILES = "https://github.com/OpenDNA-project/DNAtelier/blob/main/"
CSS = """:root{--good:#fbf3dc;--cli:#e5f0ea;--bg:#fff;--fg:#1d2330;--mut:#5b6575;--line:#d9dee7;--acc:#e0245e;--panel:#f5f7fa;--code:#eaeef4}
@media(prefers-color-scheme:dark){:root{--good:#2b2616;--cli:#17271f;--bg:#14171d;--fg:#e4e8ef;--mut:#9aa5b5;--line:#2c333f;--panel:#1b2029;--code:#262d39}}
html{scroll-behavior:smooth}body{margin:0;background:var(--bg);color:var(--fg);font:15px/1.55 system-ui,Segoe UI,sans-serif}
.wrap{display:grid;grid-template-columns:260px minmax(0,1fr);gap:32px;padding:24px 16px}
@media(max-width:900px){.wrap{grid-template-columns:minmax(0,1fr);padding-top:60px}nav{position:fixed!important;top:0!important;left:0;bottom:0;width:min(320px,85vw);max-height:none!important;z-index:2;border-radius:0;transform:translateX(-105%);transition:transform .2s;box-shadow:0 0 24px rgba(0,0,0,.25)}body.toc nav{transform:none}.toc-button{display:block!important}}
.toc-button{display:none;position:fixed;top:10px;left:10px;z-index:3;background:var(--panel);color:var(--fg);border:1px solid var(--line);border-radius:8px;padding:6px 12px;font:inherit;font-weight:600;cursor:pointer}
main img{max-width:100%;border:1px solid var(--line);border-radius:6px}
h1{font-size:26px;margin:1.6em 0 .3em}main>h1:first-child{margin-top:.2em}h2{font-size:19px;margin-top:1.6em;border-bottom:1px solid var(--line);padding-bottom:4px}h3{font-size:16px;margin:1.4em 0 .3em}
table{border-collapse:collapse;width:100%;font-size:13.5px;margin:.6em 0}th,td{border:1px solid var(--line);padding:5px 8px;vertical-align:top;text-align:left}th{background:var(--panel)}
pre{overflow-x:auto}table{display:block;overflow-x:auto}code{background:var(--code);padding:1px 5px;border-radius:4px;font-size:.92em}
blockquote{margin:1em 0;padding:.4em 1em;border-left:4px solid var(--acc);background:var(--panel);color:var(--mut)}
li{margin:.15em 0}hr{border:0;border-top:1px solid var(--line);margin:2.5em 0 0}a{color:var(--acc)}
nav{position:sticky;top:12px;align-self:start;max-height:calc(100vh - 24px);overflow:auto;background:var(--panel);border:1px solid var(--line);border-radius:8px;padding:6px 14px}
nav h2{margin-top:.4em;border:0}nav ul{list-style:none;padding-left:14px}nav>ul{padding-left:0}nav li{margin:.3em 0}nav a{text-decoration:none;color:var(--fg)}nav a:hover{color:var(--acc)}
figure{display:flex;flex-direction:column;margin:.7em 0}figure img{display:block;max-width:100%}
figcaption{color:var(--mut);font-size:13.5px;margin-top:.3em}figcaption ul{list-style:none;margin:0;padding:0}figcaption li{margin:0 0 .5em}
figcaption.legend{order:2;margin:.5em 0 .8em}
main p{margin:.5em 0}main ul,main ol{margin:.4em 0}main li{margin:.1em 0}main h1{margin:1.1em 0 .3em}main h2{margin:1.1em 0 .3em;padding-bottom:2px}main h3{margin:.9em 0 .2em}
main pre{margin:.5em 0}main table{margin:.4em 0}main hr{margin:1.5em 0 0}
li img{height:1.7em;width:auto;vertical-align:middle;border:0;border-radius:0;margin-right:.4em}
aside.side{box-sizing:border-box;margin:.8em 0;padding:6px 10px;border:1px solid var(--line);border-radius:5px;font-size:14px}
aside.good{background:var(--good)}aside.cli{background:var(--cli)}
aside.side>*:first-child,aside.side>*:first-child *{margin-top:0}aside.side>*:last-child{margin-bottom:0}
aside.side h2{font-size:15px;margin:0 0 .3em;padding:0;border:0}aside.side p{margin:.3em 0}aside.side ul,aside.side ol{margin:.3em 0;padding-left:1.1em}aside.side li{margin:.1em 0}
aside.side table{font-size:12.5px;margin:.3em 0}aside.side pre{font-size:12.5px;margin:.3em 0}
details.folded{max-width:1340px}details.folded>p,details.folded>ul,details.folded>ol,details.folded>aside{max-width:980px}
/* wide windows: the text stops at the width of the pictures and the legends and side panels stack in the freed column at its right */
/* wide windows: a legend floats at the right of its picture (the text goes on beside it when it is taller); a wide picture pushes it into the column at the right */
@media(min-width:1100px){details.rail{padding-right:360px;display:flow-root}
figure.lg{display:block;width:min(calc(var(--w) + 360px),calc(100% + 360px))}
figure.lg>figcaption.legend{float:right;width:340px;margin:0 0 .6em 20px}
figure.lg .pic{overflow:hidden}}
details.folded>summary{cursor:pointer;list-style:none}details.folded>summary::-webkit-details-marker{display:none}
details.folded>summary h1{display:inline-block;margin-top:.6em;margin-bottom:0}details.folded>summary h1::before{content:"▸ ";color:var(--acc)}
details.folded[open]>summary h1::before{content:"▾ "}details.folded>summary .hint{display:block;color:var(--mut);margin:.2em 0 1em}
details.folded[open]>summary .hint{display:none}details.folded[open]>summary h1{margin-bottom:.3em}"""


def png_width(path):
    """The width in pixels of a picture of the guide (from its PNG header): a legend sits as far from the left as its picture is wide."""
    return struct.unpack(">I", (GUIDE / path).read_bytes()[16:20])[0]


SIDE = re.compile(r'(<p><a id="(?:c\d+|ac)-s\d+"></a></p>\n)(<h2>\d+\. (Good to know|From the command line)</h2>)(.*?)(?=<p><a id="(?:c\d+|ac)-s\d+"></a></p>\n<h2>|\Z)', re.S)


def side_blocks(body):
    """A chapter's "Good to know" and "From the command line" sections as boxes in the text, each category on a background of its own,
    with no section number in the title."""
    def box(m):
        return (f'<aside class="side {"good" if m.group(3) == "Good to know" else "cli"}">{m.group(1)}'
                f'{re.sub(r"<h2>\d+\. ", "<h2>", m.group(2))}{m.group(4)}</aside>\n')
    body = SIDE.sub(box, body)
    while (m := re.search(r"<p>Good to know:</p>\n<ul>", body)):   # the same box for a plain "Good to know:" list
        end = list_end(body, m.end() - 4)
        body = f'{body[:m.start()]}<aside class="side good"><h2>Good to know</h2>\n{body[m.end() - 5:end]}</aside>\n{body[end:]}'
    return body


PICTURE = re.compile(r'<p><img alt="([^"]*numbered[^"]*)" src="([^"]+)" /></p>\n')
LEGEND = re.compile(r'<ul>\n<li><strong>\d+ · ')   # (the first number of a legend can be several: "2 · 3 · 4 · The options")
TAGS = re.compile(r'</?ul>')


def list_end(text, start):
    """Where the list opened at `start` ends (its own </ul>, past the lists nested in it)."""
    depth = 0
    for t in TAGS.finditer(text, start):
        depth += -1 if t.group(0) == '</ul>' else 1
        if not depth:
            return t.end() + (text[t.end()] == '\n')



def legends_beside_pictures(html):
    """The pictures of numbered areas whose legend is not right under them: it is the list further down the section, the "N · name"
    headings of the section after it (the main window), or the numbers written in the picture's own caption (the tutorial's)."""
    while True:
        m = PICTURE.search(html)
        if not m:
            return html
        alt, rest = m.group(1), html[m.end():]
        stop = rest.find("<h2>")
        found = LEGEND.search(rest[:stop if stop >= 0 else len(rest)])
        if found:
            found = SimpleNamespace(start=lambda f=found: f.start(), end=lambda f=found: list_end(rest, f.start()), group=lambda _, f=found: rest[f.start():list_end(rest, f.start())])
        numbered = re.search(r"numbered: (.+)$", alt)
        if found:
            legend, rest = found.group(0), rest[:found.start()] + rest[found.end():]
        elif numbered:
            items = re.findall(r"(.+?) \((\d+)\)(?:, |$)", numbered.group(1))
            legend = "<ul>\n" + "\n".join(f"<li><strong>{n} ·</strong> {t}</li>" for t, n in items) + "\n</ul>"
        else:
            cut = rest.find("</details>")
            heads = re.findall(r"<h3>(\d+) · ([^<]+)</h3>", rest[:cut])
            # each name leads to the section that explains the area, so the headings take an id
            rest = re.sub(r"<h3>(\d+) · ", r'<h3 id="area-\1">\1 · ', rest[:cut]) + rest[cut:]
            legend = "<ul>\n" + "\n".join(f'<li><strong>{n} ·</strong> <a href="#area-{n}">{t}</a></li>' for n, t in heads) + "\n</ul>" if heads else ""
        alt = re.sub(r", numbered: .+$", "", alt)
        figure = (f'<figure class=lg style="--w:{png_width(m.group(2))}px"><figcaption class=legend>{legend}</figcaption><div class=pic><img alt="{alt}" src="{m.group(2)}"></div></figure>\n'
                  if legend else f'<figure><img alt="{alt}" src="{m.group(2)}"></figure>\n')
        html = html[:m.start()] + figure + rest


def place_sides(html):
    """A chapter with a legend beside a picture gets the narrow text column and the column at its right."""
    def chapter(m):
        rail = "figcaption class=legend" in m.group(2)
        return m.group(1).replace("class=folded", "class=\"folded rail\"" if rail else "class=folded") + m.group(2) + "</details>"
    return re.sub(r"(<details class=folded[^>]*><summary>.*?</summary>)(.*?)</details>", chapter, html, flags=re.S)


def main():
    md = (GUIDE / "DNAtelier-guide.md").read_text(encoding="utf-8").replace("\r\n", "\n")
    m = re.search(r"## Contents\n\n(.*?)\n(?=\n---)", md, re.S)
    toc, body = m.group(0), md.replace(m.group(0), "")
    # on a narrow window the contents are a drawer the button opens, and a click on a heading closes it
    script = ("<button class=toc-button onclick=\"document.body.classList.toggle('toc')\">&#9776; Contents</button>"
              "<script>document.querySelector('nav').onclick=function(e){if(e.target.closest('a'))document.body.classList.remove('toc')}\n"
              # a link into a folded chapter (the contents, Help > Tutorial, the website) unfolds it
              "function unfold(){var e=location.hash&&document.getElementById(decodeURIComponent(location.hash.slice(1)));"
              "var d=e&&e.closest('details'),c=0;while(d){if(!d.open){d.open=true;c=1}d=d.parentElement.closest('details')}if(c)e.scrollIntoView()}"
              "addEventListener('hashchange',unfold);unfold()</script>")
    conv = lambda t: markdown.markdown(t, extensions=["tables", "fenced_code"])
    html = (f"<!doctype html><meta charset=utf-8><meta name=viewport content='width=device-width,initial-scale=1'><title>DNAtelier guide</title>"
            f"<style>{CSS}</style><div class=wrap><nav>{conv(toc)}</nav><main>{conv(body)}</main></div>{script}")
    def embed(g):   # the pictures of the program (images/*.png) travel in the page
        return 'src="data:image/png;base64,' + base64.b64encode((GUIDE / g.group(1)).read_bytes()).decode() + '"'

    # every chapter and annex folds under its title; the tutorial starts folded, the others open. A part's title or the Annexes title is
    # not folded: it ends the chapter before it (with the rule that comes just before it).
    heading = re.compile(r'(<hr />\n)?(<p><a id="([^"]+)"></a></p>\n)(<h1>.*?</h1>)', re.S)
    marks, out, last = list(heading.finditer(html)), [], 0
    for i, m in enumerate(marks):
        out.append(html[last:m.start()])
        chapter = re.match(r"(chapter-\d+|annex-[a-z])$", m.group(3))
        end = marks[i + 1].start() if i + 1 < len(marks) else html.index("</main>")   # (the last one stops at the end of the text)
        last = end
        if chapter:
            tutorial = m.group(3) == "chapter-0"
            hint = "<span class=hint>About 25 minutes: click to open the tutorial.</span>" if tutorial else ""
            body = side_blocks(html[m.end():end])
            out.append(f'{m.group(1) or ""}<details class=folded{"" if tutorial else " open"}><summary><a id="{m.group(3)}"></a>{m.group(4)}{hint}</summary>'
                       f'{body}</details>\n')
        else:
            out.append(html[m.start():end])
    html = "".join(out) + html[last:]
    assert 'id="chapter-0"></a><h1>' in html, "the tutorial (chapter 0) was not found in the guide"
    html = legends_beside_pictures(html)
    # a picture with its caption (the alt text) under it, so the numbers in the caption read beside the numbered picture
    html = re.sub(r'<p><img alt="([^"]*)" src="([^"]+)" /></p>', r'<figure><img alt="\1" src="\2"></figure>', html)
    html = place_sides(html)
    html = re.sub(r'src="(images/[^"]+)"', embed, html)
    # a link to a file of the repository (../AGENT_GUIDE.md) opens it on GitHub: the page is read from the program's folder and the website
    html = re.sub(r'href="(?!#|[a-z]+:)([^"]+)"',
                  lambda g: f'href="{REPO_FILES}{posixpath.normpath("docs/guide/" + g.group(1))}"', html)
    ids = set(re.findall(r'id="([^"]+)"', html))
    missing = sorted({t for t in re.findall(r'href="#([^"]+)"', html) if t not in ids})
    (GUIDE / "DNAtelier-guide.html").write_text(html, encoding="utf-8")
    print(f"DNAtelier-guide.html: {len(ids)} anchors, {len(missing)} links without a target", missing[:10])


if __name__ == "__main__":
    main()
