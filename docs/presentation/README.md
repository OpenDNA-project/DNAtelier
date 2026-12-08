# The slide deck

`DNAtelier.pptx` is a twelve-slide talk about the program, about twenty minutes with questions, and
`notes.md` is its speaker notes, one paragraph per slide. Both are written by `build.js`; the notes
are in the deck's own notes pane as well, so a presenter needs nothing but the file.

The deck uses **no picture of its own**. Every screenshot is one that is already in `docs/images` or
`docs/guide/images`, and the two that are not used as they are — the wordmark, and a strip of
`docs/images/editor.png` — are made from those same files by `prepare.py`. Nothing here takes a new
screenshot, so the deck follows the program exactly as far as those pictures do: when a screenshot is
remade (`scripts/make_screenshots.py`, `scripts/make_guide_images.py`), rebuild the deck.

## Rebuilding it

```
.venv\Scripts\python.exe docs/presentation/prepare.py     writes build/ (not committed)
npm install pptxgenjs                                     once, anywhere on the module path
node docs/presentation/build.js                           writes DNAtelier.pptx and notes.md
```

`prepare.py` needs only PySide6, which the program needs anyway. `build.js` needs `pptxgenjs` (and the
`jszip` that comes with it, which it finds by itself); if `pptxgenjs` is installed somewhere else, run
node with `NODE_PATH` pointing at that `node_modules` folder.

## What is where in build.js

The colours are DNAtelier's own (the indigo and the coral of the wordmark) and sit in one `THEME`
object at the top, which `paintTheme` writes into the deck's theme part at the end — change a colour
there and every slide follows. Three layouts (a dark title slide, a light content slide, a dark closing
slide) carry the kicker, the title, the footer and the slide number; each slide then composes its own
cards and pictures on top. A slide's speaker note is the last argument of its `add(...)` call.

## The slides

1. DNAtelier — 2. the problem — 3. what it is — 4. the window — 5. views and the shared selection —
6. features — 7. primers and PCR — 8. assembly — 9. reads and tracks — 10. the command line and agents —
11. the tutorial in three pictures — 12. install and licence.
