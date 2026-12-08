// Writes DNAtelier.pptx and notes.json beside this file, from pictures already in the repository.
//
//   .venv\Scripts\python.exe docs/presentation/prepare.py     # the two derived pictures, into build/
//   npm install pptxgenjs && node docs/presentation/build.js    # the deck itself
//
// See README.md beside this file. Nothing here takes a new screenshot: every picture is one of
// docs/images, docs/guide/images, or a crop/render of those that prepare.py writes into build/.
const fs = require("fs");
const path = require("path");
const pptxgen = require("pptxgenjs");

const ROOT = path.resolve(__dirname, "..", "..");
const ART = path.join(__dirname, "build");
const img = (p) => path.join(ROOT, p);
if (!fs.existsSync(path.join(ART, "wordmark_dark.png"))) {
  throw new Error("Run  .venv\Scripts\python.exe docs/presentation/prepare.py  first: " + ART + " is missing its pictures.");
}

const THEME = {
  name: "DNAtelier",
  headFontFace: "Cambria",
  bodyFontFace: "Calibri",
  colors: {
    dk1: "1C1D2E",
    lt1: "FFFFFF",
    dk2: "2B2D6E",
    lt2: "F1EFE8",
    accent1: "F25C54",
    accent2: "2B2D6E",
    accent3: "9AA3DC",
    accent4: "1E7B34",
    accent5: "A15C00",
    accent6: "5B6573",
    hlink: "F25C54",
    folHlink: "C9CBE4",
  },
};

const pres = new pptxgen();
pres.layout = "LAYOUT_WIDE";
const C = pres.SchemeColor;
pres.theme = { headFontFace: THEME.headFontFace, bodyFontFace: THEME.bodyFontFace };
pres.title = "DNAtelier";
pres.subject = "DNAtelier: a free, offline DNA editor";
pres.author = "Antoine Champie";
pres.company = "OpenDNA-project";

const W = 13.33, H = 7.5, M = 0.6, RIGHT = W - M;
const KICK_Y = 0.42, TITLE_Y = 0.74, TOP = 1.72, FOOT_Y = 7.0;
const IMG_W = 8.1, COL_W = 3.73;                 // two-column slides
const IMG_X = RIGHT - IMG_W, COL_X = M + IMG_W + 0.3;

// ---------------------------------------------------------------- layouts
pres.defineSlideMaster({
  title: "TITLE_DARK",
  background: { color: C.text2 },
  objects: [
    { placeholder: { options: { name: "title", type: "title", x: M, y: 3.98, w: 9.6, h: 1.0, fontSize: 27, color: C.background1, align: "left", valign: "top", margin: 0 }, text: "" } },
    { placeholder: { options: { name: "body", type: "body", x: M, y: 4.85, w: 9.6, h: 1.5, fontSize: 15, color: C.background2, valign: "top", margin: 0 }, text: "" } },
  ],
});

pres.defineSlideMaster({
  title: "CONTENT",
  background: { color: C.background1 },
  objects: [
    { rect: { x: M, y: KICK_Y + 0.045, w: 0.13, h: 0.13, fill: { color: C.accent1 } } },
    { placeholder: { options: { name: "kicker", type: "body", x: M + 0.24, y: KICK_Y, w: 9.0, h: 0.26, fontSize: 10.5, bold: true, color: C.accent1, charSpacing: 1.6, margin: 0, valign: "middle" }, text: "" } },
    { placeholder: { options: { name: "title", type: "title", x: M, y: TITLE_Y, w: W - 2 * M, h: 0.8, fontSize: 29, bold: true, color: C.text1, align: "left", margin: 0, valign: "top" }, text: "" } },
    { text: { text: "DNAtelier  ·  github.com/OpenDNA-project/DNAtelier", options: { x: M, y: FOOT_Y, w: 7.0, h: 0.3, fontSize: 9.5, color: C.accent6, margin: 0, valign: "middle" } } },
  ],
  slideNumber: { x: RIGHT - 0.6, y: FOOT_Y, w: 0.6, h: 0.3, fontSize: 9.5, color: C.accent6, align: "right" },
});

pres.defineSlideMaster({
  title: "CLOSING_DARK",
  background: { color: C.text2 },
  objects: [
    { rect: { x: M, y: KICK_Y + 0.045, w: 0.13, h: 0.13, fill: { color: C.accent1 } } },
    { placeholder: { options: { name: "kicker", type: "body", x: M + 0.24, y: KICK_Y, w: 9.0, h: 0.26, fontSize: 10.5, bold: true, color: C.accent1, charSpacing: 1.6, margin: 0, valign: "middle" }, text: "" } },
    { placeholder: { options: { name: "title", type: "title", x: M, y: TITLE_Y, w: W - 2 * M, h: 0.8, fontSize: 29, bold: true, color: C.background1, align: "left", margin: 0, valign: "top" }, text: "" } },
  ],
});

// ---------------------------------------------------------------- helpers
const shadow = () => ({ type: "outer", color: "2B2D6E", blur: 14, offset: 3, angle: 90, opacity: 0.18 });

/** A screenshot on a white card with a soft shadow, plus its caption. */
function shot(slide, file, x, y, w, ratio, caption, name) {
  const h = w / ratio;
  slide.addShape(pres.ShapeType.roundRect, {
    x: x - 0.07, y: y - 0.07, w: w + 0.14, h: h + 0.14, rectRadius: 0.06,
    fill: { color: C.background1 }, line: { color: C.background2, width: 1 },
    shadow: shadow(), objectName: name + " frame",
  });
  slide.addImage({ path: file, x, y, w, h, objectName: name });
  if (caption) {
    slide.addText(caption, {
      x, y: y + h + 0.16, w, h: 0.5, fontSize: 10.5, italic: true, color: C.accent6,
      align: "left", valign: "top", margin: 0, isTextBox: true, objectName: name + " caption",
    });
  }
  return h;
}

/** A bulleted column. */
function points(slide, items, x, y, w, h, opts = {}) {
  slide.addText(
    items.map((t, i) => ({
      text: t, options: { bullet: { indent: 14 }, breakLine: i < items.length - 1 },
    })),
    Object.assign({
      x, y, w, h, fontSize: 13.5, color: C.text1, lineSpacingMultiple: 1.12,
      paraSpaceAfter: 9, valign: "top", margin: 0, isTextBox: true,
    }, opts)
  );
}

function lede(slide, text, x, y, w, color) {
  slide.addText(text, {
    x, y, w, h: 0.62, fontSize: 14.5, color: color || C.accent6, valign: "top",
    margin: 0, isTextBox: true, lineSpacingMultiple: 1.1, objectName: "lede",
  });
}

const notes = [];
function add(master, section, kicker, title, note) {
  const slide = pres.addSlide({ masterName: master, sectionTitle: section });
  if (kicker) slide.addText(kicker, { placeholder: "kicker" });
  if (title) slide.addText(title, { placeholder: "title" });
  slide.addNotes(note);
  notes.push({ title: title || "DNAtelier", note });
  return slide;
}

// ================================================================ slides
pres.addSection({ title: "Opening" });

// 1 — title ------------------------------------------------------------
{
  const s = pres.addSlide({ masterName: "TITLE_DARK", sectionTitle: "Opening" });
  s.addImage({ path: path.join(ART, "wordmark_dark.png"), x: M, y: 2.15, w: 5.6, h: 5.6 / 3.703, objectName: "wordmark" });
  s.addText("A free DNA editor that works offline", { placeholder: "title" });
  s.addText(
    "Read your files, design and assemble, align reads, and run the same functions from a command line.",
    { placeholder: "body" }
  );
  s.addText("Free software under the AGPL  ·  Windows, macOS, Linux  ·  No account, no upload", {
    x: M, y: 6.4, w: 10.5, h: 0.3, fontSize: 11.5, color: C.accent3, margin: 0, isTextBox: true, objectName: "title strapline",
  });
  const note =
    "This is DNAtelier: a desktop program for working on DNA sequences — plasmids, genomes, reads — that runs entirely on your own machine. " +
    "It is free software under the AGPL, there is no account and nothing is uploaded. In the next twenty minutes I want to show three things: " +
    "that everything you need sits in one window over one file, that the tools in it are the ones you actually use day to day, and that the " +
    "same code is callable from a command line, so an agent or a script gets exactly the result the window would give.";
  s.addNotes(note);
  notes.push({ title: "DNAtelier", note });
}

// 2 — the problem ------------------------------------------------------
{
  const s = add("CONTENT", "Opening", "THE PROBLEM", "One construct, several programs",
    "Think about what a single cloning job costs you in programs. The design lives in a sequence editor. The sequencing reads go to a genome " +
    "browser, because the editor cannot show a BAM. The primers end up in a spreadsheet, scored by whatever calculator you had open. Each " +
    "handover is an export and an import, and every one of them loses something: the annotations, the colours, which primer was for what. " +
    "Worse, the moment you edit a base in one program, every file you exported from it is quietly stale. None of this is hard science — it is " +
    "just spread out, and increasingly it is spread out across browser tabs on somebody else's machine, behind an account.");
  lede(s, "Nothing in a cloning job is hard. It is just spread across programs that do not share a file.", M, TOP, W - 2 * M);

  const cards = [
    ["1", "Three programs, one plasmid", "The design in a sequence editor, the reads in a genome browser, the primers in a spreadsheet."],
    ["2", "Every handover loses something", "Export, import, re-annotate. Edit one base and every file you exported from it is stale."],
    ["3", "And it moved to the browser", "An account, an upload, a connection — for sequences that never needed to leave your machine."],
  ];
  const cw = (W - 2 * M - 2 * 0.36) / 3;
  cards.forEach(([n, head, body], i) => {
    const x = M + i * (cw + 0.36);
    s.addShape(pres.ShapeType.roundRect, {
      x, y: 2.68, w: cw, h: 2.72, rectRadius: 0.05, fill: { color: C.background2 },
      line: { color: C.background2 }, objectName: `problem card ${n}`,
    });
    s.addShape(pres.ShapeType.ellipse, { x: x + 0.38, y: 3.02, w: 0.52, h: 0.52, fill: { color: C.accent1 }, objectName: `problem dot ${n}` });
    s.addText(n, { x: x + 0.38, y: 3.02, w: 0.52, h: 0.52, fontSize: 17, bold: true, color: C.background1, align: "center", valign: "middle", margin: 0, isTextBox: true });
    s.addText(head, { x: x + 0.38, y: 3.72, w: cw - 0.76, h: 0.72, fontSize: 15, bold: true, color: C.text2, valign: "top", margin: 0, isTextBox: true });
    s.addText(body, { x: x + 0.38, y: 4.14, w: cw - 0.76, h: 1.2, fontSize: 12.5, color: C.text1, valign: "top", margin: 0, isTextBox: true, lineSpacingMultiple: 1.12 });
  });
  s.addText(
    [{ text: "DNAtelier puts all three in one window, over one file — ", options: { color: C.text1 } },
     { text: "and keeps the file on your machine.", options: { bold: true, color: C.text2 } }],
    { x: M, y: 5.95, w: W - 2 * M, h: 0.4, fontSize: 15, valign: "top", margin: 0, isTextBox: true, objectName: "problem close" }
  );
}

pres.addSection({ title: "One window" });

// 3 — what DNAtelier is ------------------------------------------------
{
  const s = add("CONTENT", "One window", "WHAT IT IS", "One window over one file",
    "DNAtelier is a desktop editor that opens the formats you already have — GenBank, SnapGene .dna, FASTA, EMBL, .ape — and writes them back. " +
    "A whole project, with its tracks, highlights and what each view is showing, saves into one file. It goes online only for the things you ask " +
    "it to do: fetching a record from NCBI, pulling a 3D structure, checking for an update — and it tells you before it does. This picture is four " +
    "corners of the same program: the sequence with its features, a Gibson assembly with every junction checked, mapped reads with their coverage, " +
    "and Cas9 guides with their off-targets. Four jobs that would normally be four programs.");
  shot(s, img("docs/images/hero.png"), (W - 9.6) / 2, 1.82, 9.6, 2.119,
    "One program: the sequence and its features, an assembly with every junction checked, mapped reads with their coverage, and Cas9 guides with their off-targets.",
    "hero");
}

// 4 — the window -------------------------------------------------------
{
  const s = add("CONTENT", "One window", "THE WINDOW", "Menus, tabs, panes, status bar",
    "The window is deliberately ordinary. Menus and a toolbar at the top, then a row of file tabs — several files open at once, each with its own " +
    "views and its own undo — then the panes, then a status bar that tells you what is selected. The part worth pointing at is the pane title bar: " +
    "it is a view picker. A pane is not fixed to one job; you choose what it shows. The default layout is the Sequence on the left with the Map and " +
    "the Features on the right, but if you want three alignments or a protein beside the bases, you just pick them. The picture is annotated with " +
    "fourteen areas; chapter 1 of the guide walks through each of them.");
  points(s, [
    "Menus and a toolbar, then file tabs, view tabs and the switches that hide or show a layer.",
    "Several files open at once — each file tab keeps its own views, its own tracks and its own undo history.",
    "Each pane's title bar is a view picker: the pane shows whatever you choose, not a fixed job.",
    "A status bar that always says what is selected, and where it is.",
  ], M, TOP + 0.08, COL_W, 4.6);
  shot(s, img("docs/guide/images/main_window_annotated.png"), IMG_X, TOP, IMG_W, 1.702,
    "The main window with its fourteen areas numbered — chapter 1 of the guide.", "window");
}

// 5 — views and the shared selection -----------------------------------
{
  const s = add("CONTENT", "One window", "ONE SELECTION", "Select once, and every view follows",
    "This is the idea the whole program is built on. There is one open file, one selection in it, and one undo history — and every pane is a view " +
    "of that, not a copy of it. Click a gene in the Features table and it is selected on the map, highlighted in the bases, centred in the reads " +
    "above it, and translated in the Protein view, all at once. Edit a base and the change is already in the map, in the reads and in the primer " +
    "table; there is nothing to refresh and nothing to re-export. That is what the picture shows: the same protein-coding gene, at the same moment, " +
    "in the Alignment view, in the sequence and in the Protein view.");
  shot(s, img("docs/images/data_kinds.png"), M, TOP, IMG_W, 1.702,
    "The same selected gene at the same moment: the reads over it, its bases, and the protein it codes for.", "views");
  points(s, [
    "One file, one selection, one undo history — every pane is a view of it, never a copy.",
    "Sequence, Map, Alignment, Features, Primers, Protein, and the tool tabs.",
    "Edit a base and the map, the reads and the primer table already know.",
    "DNA, proteins, reads, variants and tracks, all on the same coordinates.",
  ], COL_X, TOP + 0.08, COL_W, 4.6);
}

pres.addSection({ title: "The work" });

// 6 — features ---------------------------------------------------------
{
  const s = add("CONTENT", "The work", "FEATURES", "Annotations that move with the bases",
    "A feature is any gene, promoter, terminator, origin, tag or note of your own. It carries a name, a type, a location in GenBank syntax, a " +
    "direction, a colour and whatever qualifiers you want to hang on it. Two things matter here. First, a feature that runs through the origin of a " +
    "circular plasmid is a join, and it stays one feature — it is not silently cut in two, which is where a lot of tools quietly lose your " +
    "annotation. Second, features move with their bases: insert fifty bases upstream and everything downstream shifts with them, and that is what " +
    "gets written back into the GenBank file. Detect Features goes the other way: it tells you what is already in a sequence you were handed.");
  const fw = (W - 2 * M - 0.4) / 2;
  [
    ["What a feature carries", "A name, a type, a GenBank location (1-based, both ends included), a direction, a colour and free qualifiers."],
    ["Through the origin, still one feature", "On a circular sequence it is written as a join, and it is not quietly cut in two."],
    ["They move with their bases", "Edit the sequence and the features follow, and that is what is written back into the GenBank file."],
    ["Or let the program name them", "Detect Features says what is already in a sequence you were handed, against the Features Database."],
  ].forEach(([head, body], i) => {
    const x = M + (i % 2) * (fw + 0.4), y = TOP + 0.02 + Math.floor(i / 2) * 0.95;
    s.addShape(pres.ShapeType.ellipse, { x, y: y + 0.07, w: 0.17, h: 0.17, fill: { color: C.accent1 }, objectName: `feature dot ${i + 1}` });
    s.addText(head, { x: x + 0.32, y, w: fw - 0.32, h: 0.3, fontSize: 13.5, bold: true, color: C.text2, margin: 0, valign: "top", isTextBox: true });
    s.addText(body, { x: x + 0.32, y: y + 0.32, w: fw - 0.32, h: 0.55, fontSize: 12, color: C.text1, margin: 0, valign: "top", isTextBox: true, lineSpacingMultiple: 1.1 });
  });
  shot(s, path.join(ART, "features_strip.png"), M, 3.70, 12.13, 4.211,
    "The same features twice: coloured in the bases, and listed with their type, location and strand.", "features");
}

// 7 — primers and PCR --------------------------------------------------
{
  const s = add("CONTENT", "The work", "PRIMERS AND PCR", "Every pair comes with its checks",
    "Select a region, right-click, Design Primers. You get a PCR tab with the pairs ranked best first, and for the pair you choose, the full set of " +
    "checks: hairpin, self-dimer, heterodimer, the 3-prime end, and specificity. Specificity is the one that matters and the one that is usually " +
    "missing: a primer is only unique against something, so there are two checks, one against the sequence itself and one against a background genome you " +
    "set — the host your plasmid is going into. In this picture no genome is set yet, and the row says so rather than passing quietly. And there is " +
    "exactly one scoring ruleset in the program. The PCR designer, the Primers panel, the " +
    "KLD designer and the Assembly oligos all call it, with every limit exposed as a setting, so two tools can never disagree about the same primer.");
  shot(s, img("docs/guide/images/pcr.png"), M, TOP, IMG_W, 1.702,
    "The PCR tab: the five best pairs for the selected region, and every check for the pair in use.", "primers");
  points(s, [
    "Design for a selected region: target Tm, primer length and a search window you set.",
    "Tm, GC, 3′ clamp, runs, hairpin, self-dimer, heterodimer and where it binds — each row opens.",
    "Two specificity checks: against the sequence itself, and against a background genome you set.",
    "One ruleset: PCR, the Primers panel, KLD and the assembly oligos all score the same way.",
  ], COL_X, TOP + 0.08, COL_W, 4.6);
}

// 8 — assembly ---------------------------------------------------------
{
  const s = add("CONTENT", "The work", "ASSEMBLY", "Every junction checked before you order",
    "Assembly takes pieces of DNA and gives you the product plus the oligos that make the joins work. Gibson and HiFi, restriction and ligation, " +
    "KLD, with Golden Gate and Recombineering still being finished — those two carry a WIP badge in the program, and I would rather say so than let " +
    "you find out. You set how many fragments, the overlap length, the overlap Tm and the annealing Tm, and each junction is checked and shown to " +
    "you before anything is ordered. The oligos are scored by the same primer rules as everything else. One safety property worth stating: assembly " +
    "never modifies the files you build from. The product opens as a new unsaved sequence, so a bad design costs you nothing.");
  points(s, [
    "Gibson / HiFi, Restriction / ligation and KLD; Golden Gate and Recombineering carry a WIP badge.",
    "1 to 12 fragments. You set the overlap, the overlap Tm and the annealing Tm.",
    "Every junction is checked and shown before you order anything.",
    "The oligos are scored by the same primer rules as the rest of the program.",
    "Nothing you built from is changed: the product opens as a new unsaved file.",
  ], M, TOP + 0.08, COL_W, 4.6);
  shot(s, img("docs/images/assembly_gibson.png"), IMG_X, TOP, IMG_W, 1.702,
    "A Gibson design: the fragments, the designed oligos and the state of every junction.", "assembly");
}

// 9 — reads and tracks -------------------------------------------------
{
  const s = add("CONTENT", "The work", "READS AND TRACKS", "A genome browser under your sequence",
    "The Alignment view is a genome-browser pane that sits under the sequence and shares its coordinates: reads, coverage, variants, annotations " +
    "and signal tracks, lined up with the bases above them. It reads BAM, BED, GFF and GTF, VCF, bigWig, bigBed and bedGraph, it will take a UCSC " +
    "track hub, and it will show a multiple alignment. Tracks sit beside the sequence rather than inside it — they are not part of the file — and a " +
    "project file remembers which ones you had loaded and what each view was showing. Local Align is the quick version: paste a sequence, and it " +
    "lines it up against yours and finds the pieces, the inversions and the deletions.");
  shot(s, img("docs/images/reads_coverage.png"), M, TOP, IMG_W, 1.702,
    "Coverage, variants and reads as tracks, with the sequence pane on the same coordinates.", "reads");
  points(s, [
    "Reads, coverage, variants, annotations and signals, under the sequence and on its coordinates.",
    "BAM, BED, GFF/GTF, VCF, bigWig, bigBed, bedGraph, UCSC track hubs and multiple alignments.",
    "Tracks sit beside the sequence, not inside it; a project file remembers them.",
    "Local Align pastes a sequence against yours and finds pieces, inversions and deletions.",
  ], COL_X, TOP + 0.08, COL_W, 4.6);
}

pres.addSection({ title: "Automation" });

// 10 — the command line and agents -------------------------------------
{
  const s = add("CONTENT", "Automation", "THE COMMAND LINE", "The same functions, with or without a window",
    "DNAtelier-cli is the same program with no window. That is not a figure of speech: the command calls the function the panel calls, with the same " +
    "defaults, the same limits and the same checks, so a result on the command line is the result the window would have given. Answers come back as " +
    "JSON; a problem is one ERROR line and exit code 1. Every command ships a recipe written for agents — skills list names them, skills show prints " +
    "one — and the rules are strict on purpose: look before you write, check before you run, show the settings and wait for the user's go-ahead, and " +
    "relay every warning. The point to take away is that the agent does none of the biology. It fills in a table and calls the tool, and the files " +
    "it writes open straight back in the window, as the picture shows.");
  const cw = (W - 2 * M - 0.4) / 2;
  const rows = [
    ["It is the program, not a port", "The command calls the same function as the panel, with the same defaults, limits and checks."],
    ["Built for agents to read", "JSON answers, one ERROR line and exit code 1 on failure, and a written recipe for every command."],
    ["The agent does none of the biology", "It turns your data into the tool's input and calls the tool. The science stays in one place."],
    ["Straight back into the window", "Files written on the command line open in the window with their primers, features and checks."],
  ];
  rows.forEach(([head, body], i) => {
    const x = M + (i % 2) * (cw + 0.4), y = TOP + Math.floor(i / 2) * 0.95;
    s.addShape(pres.ShapeType.ellipse, { x, y: y + 0.07, w: 0.17, h: 0.17, fill: { color: C.accent1 }, objectName: `cli dot ${i + 1}` });
    s.addText(head, { x: x + 0.32, y, w: cw - 0.32, h: 0.3, fontSize: 13.5, bold: true, color: C.text2, margin: 0, valign: "top", isTextBox: true });
    s.addText(body, { x: x + 0.32, y: y + 0.32, w: cw - 0.32, h: 0.55, fontSize: 12, color: C.text1, margin: 0, valign: "top", isTextBox: true, lineSpacingMultiple: 1.1 });
  });
  shot(s, img("docs/images/agent.png"), M, 3.70, 12.13, 4.298,
    "Ten KLD designs made on the command line, and one of them opened in the window with its primers.", "agent");
}

pres.addSection({ title: "Getting started" });

// 11 — the tutorial ----------------------------------------------------
{
  const s = add("CONTENT", "Getting started", "THE TUTORIAL", "Twenty-five minutes, offline, on files that ship with it",
    "Chapter 0 of the guide is one story, and it is the honest test of everything on the slides before this one. You designed a plasmid, you built " +
    "it, you sequenced the clone, and something is wrong. Open the design. Load the reads: every read carries a change in araC, and 28 bases are missing " +
    "at position 4,809 with no feature to explain them. Detect Features tells you what that piece was. You edit a copy to match what you actually have, " +
    "and then a Gibson assembly " +
    "puts the missing piece back, with every junction checked. Step six hands the next job to an agent on the command line — ten KLD designs — and " +
    "opens the result back in the window. Twenty-five minutes, no internet, no account, on files that come with the program, so nothing touches " +
    "your own data. Help, then Tutorial, opens it.");
  lede(s, "Chapter 0 repairs a broken clone: the reads show a stretch missing from it, Detect Features names the piece, and a Gibson assembly puts it back.", M, TOP - 0.1, W - 2 * M);

  const steps = [
    ["docs/guide/images/tutorial_open.png", "1 · Open the plasmid — the design, in the default layout."],
    ["docs/guide/images/tutorial_reads.png", "2 · Load the reads — 28 bases missing at 4,809, with no feature to explain them."],
    ["docs/guide/images/tutorial_gibson.png", "3 · Repair it — two junctions, four oligos, a circle that closes."],
  ];
  const sw = (W - 2 * M - 2 * 0.34) / 3;
  steps.forEach(([file, caption], i) => {
    shot(s, img(file), M + i * (sw + 0.34), 2.62, sw, 1.702, caption, `tutorial ${i + 1}`);
  });
  s.addShape(pres.ShapeType.roundRect, {
    x: M, y: 5.72, w: W - 2 * M, h: 0.86, rectRadius: 0.05, fill: { color: C.background2 },
    line: { color: C.background2 }, objectName: "tutorial footnote card",
  });
  s.addText(
    [{ text: "Step 6: ", options: { bold: true, color: C.text2 } },
     { text: "the next job goes to an agent — ten KLD designs on the command line, opened back in the window. The guide then covers every view and every tool.", options: { color: C.text1 } }],
    { x: M + 0.34, y: 5.72, w: W - 2 * M - 0.68, h: 0.86, fontSize: 12.5, valign: "middle", margin: 0, isTextBox: true, objectName: "tutorial footnote" }
  );
}

// 12 — install and licence ---------------------------------------------
{
  const s = add("CLOSING_DARK", "Getting started", "INSTALL AND LICENCE", "Download it, and it is yours",
    "It is a download and a double-click: Windows 10 or 11, macOS 14 and up on Apple Silicon or Intel, and Linux as an AppImage on glibc 2.35 and " +
    "up. The releases page says what each file needs. The licence is the AGPL version 3 — free software, source included, and anything you build on " +
    "it stays free too; third-party components keep their own licences and the methods implemented are cited in Help, Citations. There is no " +
    "account and nothing is uploaded: the program goes online only for an NCBI import, a 3D structure or the update check, and it says so first. " +
    "What is sent and what is kept is written out in PRIVACY.md. Forks are welcome under another name. Start with Help, then Tutorial.");
  const cards = [
    ["Windows", "10 and 11", "Installer or a portable folder."],
    ["macOS", "14 and up", "Apple Silicon or Intel."],
    ["Linux", "AppImage", "glibc 2.35 and up."],
  ];
  const cw = (W - 2 * M - 2 * 0.36) / 3;
  cards.forEach(([os, ver, note], i) => {
    const x = M + i * (cw + 0.36);
    s.addShape(pres.ShapeType.roundRect, {
      x, y: TOP + 0.18, w: cw, h: 1.45, rectRadius: 0.05, fill: { color: C.accent2 },
      line: { color: C.accent3, width: 1 }, objectName: `install card ${os}`,
    });
    s.addText(os, { x: x + 0.34, y: TOP + 0.36, w: cw - 0.68, h: 0.36, fontSize: 17, bold: true, color: C.background1, margin: 0, valign: "top", isTextBox: true });
    s.addText(ver, { x: x + 0.34, y: TOP + 0.78, w: cw - 0.68, h: 0.32, fontSize: 14, color: C.accent1, margin: 0, valign: "top", isTextBox: true });
    s.addText(note, { x: x + 0.34, y: TOP + 1.16, w: cw - 0.68, h: 0.4, fontSize: 11.5, color: C.background2, margin: 0, valign: "top", isTextBox: true });
  });
  points(s, [
    "Free software under the GNU Affero General Public License v3.0. Source included; forks welcome under another name.",
    "No account, no upload. It goes online only for an NCBI import, a 3D structure or the update check — and says so first.",
    "What is sent and what is kept is written out in PRIVACY.md. The methods implemented are cited in Help > Citations.",
    "Start with Help > Tutorial. The guide covers every view and every tool.",
  ], M, 4.12, 8.9, 2.5, { color: C.background2, fontSize: 13.5 });
  s.addImage({ path: path.join(ART, "wordmark_dark.png"), x: 9.9, y: 4.35, w: 2.83, h: 2.83 / 3.703, objectName: "closing wordmark" });
  s.addText("github.com/OpenDNA-project/DNAtelier", {
    x: 9.9, y: 5.26, w: 3.0, h: 0.3, fontSize: 10.5, color: C.accent3, margin: 0, isTextBox: true, objectName: "closing link",
  });
  s.addText("Copyright © 2026 Antoine Champie. Third-party components keep their own licences.", {
    x: M, y: 6.75, w: 10.0, h: 0.3, fontSize: 10, color: C.accent3, margin: 0, isTextBox: true, objectName: "copyright",
  });
}

// ---------------------------------------------------------------- theme
/** pptxgenjs writes the fonts but not the colours: put THEME's palette into the deck's theme part,
 *  so every scheme colour used above resolves to it instead of Office's stock blue. */
async function paintTheme(file, theme) {
  // jszip comes with pptxgenjs, but not always where a bare require() would find it.
  const JSZip = require(require.resolve("jszip", { paths: [require.resolve("pptxgenjs")] }));
  const zip = await JSZip.loadAsync(fs.readFileSync(file));
  const part = "ppt/theme/theme1.xml";
  const xml = await zip.file(part).async("string");
  const esc = (t) => t.replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;").replace(/"/g, "&quot;");
  const order = ["dk1", "lt1", "dk2", "lt2", "accent1", "accent2", "accent3", "accent4", "accent5", "accent6", "hlink", "folHlink"];
  const missing = order.filter((k) => !/^[0-9A-Fa-f]{6}$/.test(theme.colors[k] || ""));
  if (missing.length) throw new Error("theme colours must be 6 hex digits: " + missing.join(", "));
  const scheme =
    `<a:clrScheme name="${esc(theme.name)}">` +
    order.map((k) => `<a:${k}><a:srgbClr val="${theme.colors[k].toUpperCase()}"/></a:${k}>`).join("") +
    "</a:clrScheme>";
  if (!/<a:clrScheme[\s\S]*?<\/a:clrScheme>/.test(xml)) throw new Error(part + " has no colour scheme to replace.");
  zip.file(part, xml
    .replace(/<a:clrScheme[\s\S]*?<\/a:clrScheme>/, scheme)
    .replace(/(<a:theme[^>]*\sname=")[^"]*(")/, `$1${esc(theme.name)}$2`));
  fs.writeFileSync(file, await zip.generateAsync({ type: "nodebuffer", compression: "DEFLATE" }));
}

// ---------------------------------------------------------------- write
(async () => {
  const out = path.join(__dirname, "DNAtelier.pptx");
  await pres.writeFile({ fileName: out });
  await paintTheme(out, THEME);
  const head = [
    "# Speaker notes",
    "",
    "One paragraph per slide of `DNAtelier.pptx`, in order; the same text is in each slide's own notes pane.",
    "Both come from `build.js`, so edit the note there and rebuild (see README.md) rather than editing this file.",
    "",
  ];
  const md = head
    .concat(...notes.map((n, i) => [`## ${i + 1}. ${n.title}`, "", n.note, ""]))
    .join("\r\n");
  fs.writeFileSync(path.join(__dirname, "notes.md"), md, "utf8");
  console.log("wrote " + out + " and notes.md (" + notes.length + " slides)");
})();
