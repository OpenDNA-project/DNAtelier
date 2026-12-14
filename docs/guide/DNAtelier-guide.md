# DNAtelier guide

> Written from the running program and its source. **New here? Start with the [tutorial](#chapter-0)**, 25 minutes.
> Then four parts: the principles that hold everywhere, then each view, then each tool, then the annexes to look things up in.
> **Reading this as an agent?** Everything the window does can also be done with no window through
> `DNAtelier-cli`. Every chapter ends with *From the command line*, and
> [the command-line chapter](#chapter-21) is the map. See also
> [Using DNAtelier through an AI agent](../AGENT_GUIDE.md).

## Contents

**Part 0 — Start here**

0. **[Tutorial: repair a broken clone](#chapter-0)**
    - [Open the plasmid](#c0-s1)
    - [Load the reads and find what differs](#c0-s2)
    - [Name the missing piece](#c0-s3)
    - [Edit a copy to match the clone](#c0-s4)
    - [Repair the clone by KLD](#c0-s5)
    - [Let an agent do the next job](#c0-s6)
    - [Where next](#c0-s7)

**Part 1 — General principles**

1. **[The main window](#chapter-1)**
    - [The window at a glance](#c1-s1)
    - [What each numbered area does](#c1-s2)
    - [Good to know](#c1-s3)
    - [From the command line](#c1-s4)
2. **[Opening, creating and saving files](#chapter-2)**
    - [The empty window](#c2-s1)
    - [The Welcome page](#c2-s2)
    - [Open a file you already have](#c2-s3)
    - [Make a new sequence](#c2-s4)
    - [Never lose your work](#c2-s5)
    - [Save, and export a copy](#c2-s6)
    - [From the command line](#c2-s7)
3. **[Editing and History](#chapter-3)**
    - [The window while you edit](#c3-s1)
    - [Change the bases](#c3-s2)
    - [Circular or linear, and the origin](#c3-s3)
    - [🔒 The DNA lock](#c3-s4)
    - [Undo, redo and the History](#c3-s5)
    - [Other ways to change a sequence](#c3-s6)
    - [From the command line](#c3-s7)
4. **[Search](#chapter-4)**
    - [The search bar](#c4-s1)
    - [What you can look for](#c4-s2)
    - [The options](#c4-s3)
    - [Protein motifs in the search bar](#c4-s4)
    - [Reading the result](#c4-s5)
    - [Big sequences and whole files](#c4-s6)
    - [Other ways to find something](#c4-s7)
    - [From the command line](#c4-s8)
5. **[Settings, and where things are kept](#chapter-5)**
    - [Where the choices are](#c5-s1)
    - [The Settings window](#c5-s2)
    - [The Primers page](#c5-s3)
    - [The other pages](#c5-s4)
    - [Outside the Settings window](#c5-s5)
    - [Keys, logins and setup](#c5-s6)
    - [Where it is stored](#c5-s7)
    - [The Help menu](#c5-s8)
    - [Good to know](#c5-s9)
    - [From the command line](#c5-s10)

**Part 2 — View by view**

6. **[The Sequence view](#chapter-6)**
    - [Place the cursor and select](#c6-s1)
    - [The menus of the sequence view](#c6-s2)
    - [Translation on the sequence](#c6-s3)
    - [From the command line](#c6-s4)
7. **[The Map view](#chapter-7)**
    - [What the map shows](#c7-s1)
    - [Moving around](#c7-s2)
    - [Clicking on the map](#c7-s3)
    - [A file with several chromosomes](#c7-s4)
    - [From the command line](#c7-s5)
8. **[The Alignment view](#chapter-8)**
    - [What this chapter covers](#c8-s1)
    - [Opening the Alignment view](#c8-s2)
    - [Moving around](#c8-s3)
    - [The rows that are always there](#c8-s4)
    - [Reads (BAM files)](#c8-s5)
    - [Other tracks](#c8-s6)
    - [The Tracks panel and track menus](#c8-s7)
    - [Regions, recap and images](#c8-s8)
    - [Good to know](#c8-s9)
    - [From the command line](#c8-s10)
9. **[The Features view](#chapter-9)**
    - [What a feature is](#c9-s1)
    - [Make a feature](#c9-s2)
    - [Edit, hide and delete a feature](#c9-s3)
    - [The Features view](#c9-s4)
    - [The Features Database](#c9-s5)
    - [Keeping the protein in step](#c9-s6)
    - [Exporting features](#c9-s7)
    - [From the command line](#c9-s8)
10. **[The Primers view](#chapter-10)**
    - [Primers in DNAtelier](#c10-s1)
    - [Make a primer](#c10-s2)
    - [The Primers view](#c10-s3)
    - [When a primer is said to bind](#c10-s4)
    - [The Primer Database](#c10-s5)
    - [Is the primer specific? The background genome](#c10-s6)
    - [Limits worth knowing](#c10-s7)
    - [From the command line](#c10-s8)
11. **[The Protein view](#chapter-11)**
    - [What this chapter covers](#c11-s1)
    - [The Protein view](#c11-s2)
    - [3D structure](#c11-s3)
    - [The genetic code](#c11-s4)
    - [Keeping `/translation` in step](#c11-s5)
    - [From the command line](#c11-s6)

**Part 3 — The tools**

12. **[Design primers, and PCR](#chapter-12)**
    - [Design primers for a region](#c12-s1)
    - [Order primers](#c12-s2)
    - [From the command line](#c12-s3)
13. **[Assembly](#chapter-13)**
    - [What is here](#c13-s1)
    - [The Assembly tab](#c13-s2)
    - [The methods](#c13-s3)
    - [Good to know](#c13-s4)
    - [From the command line](#c13-s5)
14. **[Restriction sites and digests](#chapter-14)**
    - [Restriction sites](#c14-s1)
    - [Restriction Digest](#c14-s2)
    - [From the command line](#c14-s3)
15. **[Cas9 and Cas12a guides](#chapter-15)**
    - [What the Spacer Finder does](#c15-s1)
    - [The nucleases](#c15-s2)
    - [Where it looks](#c15-s3)
    - [The guides table](#c15-s4)
    - [Checking specificity](#c15-s5)
    - [Use a guide](#c15-s6)
    - [Good to know](#c15-s7)
    - [From the command line](#c15-s8)
16. **[Local Align and multiple alignment](#chapter-16)**
    - [Local Align](#c16-s1)
    - [Multiple alignment](#c16-s2)
    - [From the command line](#c16-s3)
17. **[ORFs, recoding and codon usage](#chapter-17)**
    - [Detect ORFs](#c17-s1)
    - [Recode a gene, or move it to another genetic code](#c17-s2)
    - [Good to know](#c17-s3)
    - [From the command line](#c17-s4)
18. **[Detect Features and Plasmid Checkup](#chapter-18)**
    - [Find the features a file lacks](#c18-s1)
    - [Plasmid Checkup](#c18-s2)
    - [From the command line](#c18-s3)
19. **[Synthesis](#chapter-19)**
    - [Test Synthesis](#c19-s1)
    - [From the command line](#c19-s2)
20. **[NCBI, the Terminal and mapping reads](#chapter-20)**
    - [Import from NCBI](#c20-s1)
    - [The Terminal](#c20-s2)
    - [From the command line](#c20-s3)
21. **[The command line and agents](#chapter-21)**
    - [What it is](#c21-s1)
    - [The rules, in short](#c21-s2)
    - [The commands](#c21-s3)

**Annexes**

- **[Annex A: Every shortcut](#annex-a)**
    - [Main window](#aa-s1)
    - [Opening and saving](#aa-s2)
    - [Editing](#aa-s3)
    - [Search](#aa-s4)
    - [Features](#aa-s5)
    - [Primers](#aa-s6)
    - [Assembly and restriction](#aa-s7)
    - [Cas9 guides](#aa-s8)
    - [The Alignment view](#aa-s9)
    - [Protein and codons](#aa-s10)
    - [Settings](#aa-s11)
    - [The commands at a glance](#aa-s12)
- **[Annex B: File formats](#annex-b)**
    - [Formats](#ab-s1)
- **[Annex C: The command line, in full](#annex-c)**
    - [The batch commands](#ac-s1)
    - [The read-only analyses](#ac-s2)
    - [Files, records and the network](#ac-s3)
    - [Positions and mutations](#ac-s4)
    - [Reading an answer](#ac-s5)
    - [Good to know](#ac-s6)
- **[Annex D: Every setting](#annex-d)**
- **[Annex E: Glossary](#annex-e)**
- **[Annex F: Every menu item](#annex-f)**

---

<a id="part-0"></a>

# Part 0 — Start here

<a id="chapter-0"></a>

# Chapter 0: Tutorial: repair a broken clone

About 25 minutes, on files that come with the program, so nothing here touches your own data.

You designed the plasmid `tutorial_plasmid.gb` (it is `pBAD30_eilR`, a 5,936 bp plasmid). You built it, sequenced the clone and mapped the reads to your design. Something is wrong with the clone. You will:

1. open the plasmid,
2. load the reads and find what differs,
3. let Detect Features say what the missing piece is,
4. edit a copy of the plasmid to match the clone,
5. repair the clone by KLD (put the missing bases back),
6. ask an agent for ten KLD designs on the command line.

**What you need.** DNAtelier, and these files in its `demo` folder: `tutorial_plasmid.gb` (the design), `tutorial_reads.bam` (reads of the clone, mapped to the design, with its index beside it) and `tutorial_clone.gb` (the clone as sequenced, a checkpoint you can open if you get lost in step 4). **Help > Tutorial** opens this chapter and the plasmid, as a new unsaved file, so the program's own copy is never overwritten. The files are made by `scripts/make_tutorial_files.py`, which is how they are rebuilt.

Commands in grey boxes run on the command line, from a folder you can write to that holds a copy of `demo` (the installed one may be read-only). They are the same functions as the windows (see [chapter 21](#chapter-21)); the tutorial runs without them, and you can skip them.

<a id="c0-s1"></a>

## 1. Open the plasmid

**Help > Tutorial** does this for you, or choose **File > Open…** and `demo/tutorial_plasmid.gb`: both are in the **menu bar** (1).

![The tutorial plasmid in the default layout, numbered: menu bar (1), view tabs (2), Sequence (3), Map (4), Features (5), a pane's view picker (6), Circular (7), DNA lock (8), length (9)](images/tutorial_open.png)

- The file opens in a **file tab** (with a second file open, a row of file tabs appears above the view tabs). Its **view tabs** (2) hold panes: the *Sequence* (3) on the left, the *Map* (4) and the *Features* (5) on the right ([chapter 1](#chapter-1)).
- Click a feature in the Map (4): the Sequence view scrolls to it and selects its bases. The three views share one selection ([chapter 1, section 2](#c1-s2)).
- Each pane has a **view picker** (6) in its title bar. Choose another view in it and the pane changes: try *Protein* in the Features pane (5), then put *Features* back.
- It is a **circular** (7) sequence of 5,936 bp (9, status bar). The padlock (8) at the top left is open: the bases can be edited.

DNAtelier reads GenBank (`.gb`), SnapGene (`.dna`) and FASTA the same way; the others are listed in [Annex B](#annex-b).

<a id="c0-s2"></a>

## 2. Load the reads and find what differs

In a pane's view picker (1), choose **Alignment**. Then, in the **Import** menu (2), **Tracks > Track File…** and choose `demo/tutorial_reads.bam`. DNAtelier builds the index beside it if there is none.

![The reads of the clone, numbered: view picker (1), Import menu (2), locus box (3), coverage (4), reads (5), the A>G change (6), the 28 bp deletion (7), the Features row (8), the legend button (9)](images/tutorial_reads.png)

Move to the region of the change with the mouse: **hold `Ctrl` and scroll the wheel** over the reads to zoom in on the pointer, and **drag** with the left button to move along the sequence, until the ruler shows about 4,000 to 5,000 as in the picture. (The plain wheel scrolls the tracks up and down; `Shift+drag` selects bases.) To jump straight there, type `4,000-5,000` in the **locus box** (3) and press `Enter`. You see:

- **Coverage** (4) of about 30× all along.
- A few small coloured marks in single reads (5). They are **sequencing errors**: each is in one read only, so the reads do not agree with each other there, and DNAtelier does not call them.
- In the **variants** row, two boxes: **`A>G`** (6) at **4,132**, which all 30 reads have, and **`−28 bp`** (7) at **4,809**, which all the reads that cross it have. Where more than 80 % of the reads disagree with your sequence, it is a change in the clone ([chapter 8, section 5](#c8-s5)).
- The **Features** row (8) above has nothing over the deletion. The nearest names are `araC` on its left, in which the `A>G` falls, and `Probably eilR promoter` on its right.

Click the **?** at the right end of the locus row (9) to open the **alignment legend**.

The clone differs from your design in two places. The `A>G` is inside `araC`; the 28 missing bases are in a part of your file that is not annotated: we must find out whether this deletion is a problem.

From the command line:

```console
DNAtelier-cli variants demo/tutorial_plasmid.gb demo/tutorial_reads.bam
```

The answer lists the same two changes, each with its position, the number of reads and `can_apply`: true, which means DNAtelier can write it into a sequence.

<a id="c0-s3"></a>

## 3. Name the missing piece

**Detect Features** (**Feature > Detect Common Features**, `Ctrl+Shift+A`, or a pane's view picker (1)) looks for known parts that your file does not name yet.

![Detect Features on the tutorial plasmid, numbered: view picker (1), the count of parts found (2), araBAD promoter (3), Pc promoter (4), tick boxes (5), Add Ticked Features (6)](images/tutorial_detect.png)

The line under the table (2) says what was found: seven parts, five not in the file yet.

Among the rows:

- **araBAD promoter** (3), promoter, **4,809–4,836**, 100 %, *In the file: new*. These are exactly the 28 bases the clone lacks.
- **Pc promoter** (4), 4,684–4,712 on the other strand: the promoter of `araC`, next to it, which the clone still has.

The clone lost the araBAD promoter, which makes the gene after it inducible by arabinose. Your design had it, but the annotation was missing. You now know what the deletion affects.

Now put the name in your design: **untick every row except `araBAD promoter`** (tick boxes, 5) and press **Add Ticked Features** (6). The feature appears in the Map, the Sequence and the Features table, with a note saying where it came from. Then **File > Save As…** and save the plasmid as `design.gb` in a folder you can write to: this is your design from now on, with its promoter named.

The rest of the list (the terminator, the origin, the resistance promoter) is the kind of thing Detect Features finds on a sequence you got from somewhere else ([chapter 18](#chapter-18)).

From the command line (this lists the hits; the window adds them):

```console
DNAtelier-cli annotate demo/tutorial_plasmid.gb --no-plannotate
```

<a id="c0-s4"></a>

## 4. Edit a copy to match the clone

You will make the clone's sequence in the window, so that the next step has a backbone to repair.

1. **File > Save As…** and save `design.gb` as `my_clone.gb`. The window now holds the copy, and `design.gb` stays on disk as it was.
2. Click the **`araBAD promoter`** feature in the Map, or the missing 28 bp in the aligned reads. The 28 bases are selected in every view.
3. Press `Backspace` or `Delete`. The bases go.
4. Open **History** (`Ctrl+H`). The last row reads `Deleted 28 bp at 4,809–4,836` with the bases it removed. The sequence is now 5,908 bp.
5. Try **Undo** (`Ctrl+Z`) and **Redo** (`Ctrl+Y`): the 28 bases come back and go again. Click **▶ Current sequence** in the History to return to the latest state.

**Optional: the silent change.** The reads also say `A>G` at 4,132. To make your copy the clone exactly, go to the Alignment view, right-click that box and choose **Change the Sequence to Match**. It is one more History row, `A > G at 4,132`, and it leaves `araC`'s protein as it was (the codon is `TTT` before and `TTC` after: both are phenylalanine).

6. **File > Save** (`Ctrl+S`). `my_clone.gb` on disk is now the clone: the next step compares your edits with this saved sequence.

Lost? Open `demo/tutorial_clone.gb`: it is the clone as sequenced, with the change in `araC` and without the promoter.

Everything you did is in [chapter 3](#chapter-3): the changes are in words, the history has no limit, and the **🔒 DNA lock** stops any edit when you want it to.

<a id="c0-s5"></a>

## 5. Repair the clone by KLD

We need to put the 28 missing bases back. That is a small insertion in a plasmid, the job of **KLD** (kinase, ligase, DpnI): PCR around the whole plasmid with two primers back to back, the new bases riding on the 5′ end of one of them, then one mix closes the plasmid. The DNAtelier KLD tool compares your edits with the sequence as last saved, which is why you saved the clone at the end of step 4.

1. Open `design.gb` again (**File > Open…**): it opens in a tab of its own, with the promoter named. Click the **`araBAD promoter`** feature in the Map: its 28 bases are selected. Press `Ctrl+C`.
2. Go back to the `my_clone.gb` tab. Press `Ctrl+G`, type `4808` and press `Enter`: the cursor sits after base 4,808, where the promoter was. Press `Ctrl+V`.
3. **Tools > Assembly > KLD**. The tab shows your sequence (1), the **changes KLD can make** (2) with the insertion ticked, the primers and what they do (3), and the sequence **After KLD** (4) with the primers drawn on it.

![The KLD design, numbered: your sequence (1), the changes (2), the primers (3), the sequence after KLD (4), Copy Primers (5), Save as New File (6)](images/tutorial_kld.png)

- The **forward primer** starts with the 28 new bases, in lowercase, followed by the bases that anneal to the clone; the **reverse primer** starts just left of the cut and anneals only. A lowercase letter in a primer is a new base.
- Warnings are orange, in the information box (3): here the forward primer ends in several G/C and holds a run of identical bases. They do not stop anything; they say what to watch when ordering.
- **Copy Primers** (5) puts both primers on the clipboard. **Save as New File…** (6) writes the repaired plasmid, with its annotations and the primers drawn on it.

The product is 5,936 bp, circular, and starts at the same base as your design: it is your design again, with the clone's silent change if you made it, and the promoter back at its place.

From the command line, the same repair from the files and no window. Save the table as `repair.csv` next to `demo`:

Save as `repair.csv`:

```csv
id,mutation
promoter,o.4808_4809insGACGCTTTTTATCGCAACTCTCTACTGT
```

`o.4808_4809ins…` is an insertion between bases 4,808 and 4,809 of the plasmid, with the bases to insert. Then:

```console
DNAtelier-cli kld check demo/tutorial_clone.gb repair.csv
DNAtelier-cli kld run demo/tutorial_clone.gb repair.csv --out repaired
```

`repaired/promoter.gb` is your design again, with the clone's silent change; `repaired/primers.csv` holds the two primers to order.

<a id="c0-s6"></a>

## 6. Let an agent do the next job

You want to see which residues of AraC matter: replace ten of them, one at a time, by alanine. Each needs a pair of primers and an edited plasmid, by **KLD** again (step 5: PCR around the whole plasmid with primers that carry the change, then close the circle). In the window that is one row at a time in the Assembly tab ([chapter 13](#c13-s3)). For ten, hand it to an agent.

**With an agent** (Claude Code or any other that can run commands), give it this:

> The program `DNAtelier-cli` is installed. Run `DNAtelier-cli skills show index` first. In `demo/tutorial_plasmid.gb`, make an alanine scan of the residues Glu3, Gln5, Asn6, Asp7, Pro8, Leu9, Leu10, Pro11, Gly12 and Tyr13 of the protein `araC`: ten KLD designs. Check first, show me the settings, and run after I say yes. Then tell me the warnings.

**Without an agent**, the same two commands. Save the table as `ala_scan.csv`:

Save as `ala_scan.csv`:

```csv
id,mutation
araC_E3A,araC:p.Glu3Ala
araC_Q5A,araC:p.Gln5Ala
araC_N6A,araC:p.Asn6Ala
araC_D7A,araC:p.Asp7Ala
araC_P8A,araC:p.Pro8Ala
araC_L9A,araC:p.Leu9Ala
araC_L10A,araC:p.Leu10Ala
araC_P11A,araC:p.Pro11Ala
araC_G12A,araC:p.Gly12Ala
araC_Y13A,araC:p.Tyr13Ala
```

```console
DNAtelier-cli kld check demo/tutorial_plasmid.gb ala_scan.csv
DNAtelier-cli kld run demo/tutorial_plasmid.gb ala_scan.csv --out ala_scan
```

`check` writes nothing: it tells you if every row fits the protein and shows the settings (Tm, codon usage table). `run` writes, in `ala_scan/`, one edited plasmid per row with its primers drawn on it, and `primers.csv`. A lowercase letter in a primer is a new base. Open one of the `.gb` files in DNAtelier to see the primers on the sequence.

<a id="c0-s7"></a>

## 7. Where next

- Every view and tool has a section: the views in [Part 2](#part-2), the tools in [Part 3](#part-3).
- KLD was one of four assembly methods; Gibson, Golden Gate and restriction and ligation are in [chapter 13](#chapter-13).
- To design primers for a PCR of your own, [chapter 12](#chapter-12). To check Cas9 guides, [chapter 15](#chapter-15).
- Anything you can do in a window can be done by an agent: [chapter 21](#chapter-21).
- To map your own reads, assemble a genome or align many sequences, the Terminal runs the Optional tools; set them up once: [Setting up the Optional tools](#optional-tools).
- The **?** in each view's title bar gives a short reminder of that view.

---

<a id="part-1"></a>

# Part 1 — General principles

<a id="chapter-1"></a>

# Chapter 1: The main window

<a id="c1-s1"></a>

## 1. The window at a glance

A file is open here: `demo/pBAD30_eilR.gb`, a 5,936 bp plasmid, in the default layout (Sequence on the left, Map and Features on the right).

![The DNAtelier main window with 14 numbered areas](images/main_window_annotated.png)

From top to bottom the window has:

- the **menus** (1)
- a **toolbar** (2, 3, 4)
- a **row of tabs and switches** (5, 6, 7, 8, 9)
- the **panes** (10, 11, 12, 13)
- a **status bar** (14)

Every pane shows the *same* open file, so a click in one is seen in the others at once: select a gene in the Features table (13) and it is selected on the map (12) and in the sequence (11).

![One file, many views: the selection is shared](diagrams/d1-views.svg)

<a id="c1-s2"></a>

## 2. What each numbered area does

### 1 · Menu bar

Every function of the program is in one of ten menus: **File**, **Import**, **Export**, **Edit**, **View**,
**Feature**, **Primers**, **Databases**, **Tools** and **Help**. [Annex F](#annex-f) lists every item of every
one of them; the chapter that owns a function explains it. `F1` lists all the keys.

Two things the menus do *not* hold. The tools that open as a pane — Spacer Finder, Local Align, Digest, Detect
Features, Detect ORFs, Plasmid Checkup, Terminal — are picked in a pane's view picker (area 10), not from
**Tools**. And a few actions have a key but no menu entry at all; they are in [Annex A](#annex-a).


### 2 · 🔓 DNA lock and Circular

- **🔓 DNA** locks the bases, so a stray key cannot change them ([chapter 3, section 4](#c3-s4)).
- **Circular** says whether the sequence is a circle; unpress it to make it linear at a base you choose ([chapter 3, section 3](#c3-s3)).

### 3 · 🔍 Search bar

- Finds, while you type, DNA, a protein motif or a name, and counts the hits inside the box.
- **⚙** sets what is looked for. **◀** and **▶** step to the previous and next hit.
- Everything about it, with its keys, is in [chapter 4](#chapter-4).

### 4 · From / To

- Show the selected stretch, first and last base (1-based). They follow the selection, and typing in a box changes the selection ([chapter 6, section 1](#c6-s1)).

### 5 · View tabs

- The tabs of this file. The first, *Sequence · Map · Features*, is the default layout.
- **＋** adds a tab, for example a PCR or an Assembly workspace. **✕** closes one.
- Double-click a tab to rename it. Right-click it to rename, duplicate or close. Middle-click duplicates. Drag to reorder.
- With two or more files open, a row of **file tabs** appears above these. When they do not fit, they go on two rows, then scroll (the mouse wheel scrolls them).
- **▾** at the end of the file tabs lists every open file under a filter box: type part of a name or folder, then Enter or click.
- With View > Open Files > **In a Side Panel**, there are no file tabs: the **Files** button lists the files in a side panel (section 8 below).
- Keys: [section 1](#aa-s1).

### 6 · Genetic code

- The translation table in use (*Code 1* is the standard code). Click it to pick another, or to manage codon tables ([chapter 11, section 4](#c11-s4)).

### 7 · Background genome

- The genome that primers and Cas9 guides are checked against, to find other places they would bind. *No background* means only the open sequence is checked; a file always opens with none ([chapter 10, section 6](#c10-s6)).

### 8 · Filters, History and Files

Side panels that open on the right, one at a time. Click the button again to close it.

- **Filters** (funnel icon): the Display panel, which chooses what is drawn ([chapter 9, section 4](#c9-s4)).
- **History** (⧗): every change in plain English, with unlimited undo ([chapter 3, section 5](#c3-s5)).
- **Files (n)** (`Ctrl+Shift+E`), only when View > Open Files is **In a Side Panel**: the files of the window in place of the file tabs. It opens by itself when a second file opens, and stays open as you go from file to file.
    - Each line: the name (● while it has unsaved changes), its size (`5,386 bp`, or `24 sequences · 3.1 Gb`) and folder in grey (the full path in its tooltip). A click shows the file; the ✕ that shows under the mouse closes it; right-click has the file tab's menu.
    - A filter box (part of a name or folder) and **Sort**: *Tab order* (drag a line to move the file; `Ctrl+Tab` follows this order) or *Folder* (a heading per folder, A to Z; click one to fold it; files not saved yet last, under *Unsaved*).

### 9 · Display switches

Five buttons that show or hide one kind of thing in every view at once:

- annotations (features)
- primers
- restriction sites (hidden by default)
- CDS translations (the amino acids under the bases)
- transcription units

Click to toggle; right-click for the full display filter. The program remembers the switches.

### 10 · Pane header

Each pane has one.

- **Name ▾** picks what the pane shows:
    - a *view*: Sequence, Map, Alignment, Protein
    - an *annotation list*: Features, Primers, Detect Features, Detect ORFs
    - a *tool*: PCR, Spacer Finder, Local Align, Digest, Plasmid Checkup, Terminal
    - Assembly, Recombineering and Synthesis open as tabs instead
- **⚙** opens the options of this view (the same as Tools > Settings > the view's page).
- **?** shows a quick guide to this view: what you see, what you can do, what is good to know and its controls, with a button that opens this guide at that view's chapter. The database tabs have the same window.
- **◫** splits the pane to the right, **⬓** splits it below, **✕** closes it.
- Any tool can go in any pane, even twice.

### 11 · Sequence view

- Both strands as letters, with features as coloured bars, primers as arrows and CDS translations under the bases.
- Click or drag to select; type `A` `C` `G` `T` `N` to edit ([chapter 3](#chapter-3)). **＋** and **−** at the right edge change the line length. Scrolling past the end of a circular sequence continues at base 1.

### 12 · Map view

- The plasmid as a circle (a linear sequence as a line), with the scale, the features and the selection.
- Click a feature to select it. Click or drag the backbone to place the cursor or select bases. Double-click a feature to edit it.
- For a file with several chromosomes, it lists them; a click opens one.

### 13 · Features table

- One row per feature: Name, Type, Location, Length, Strand. A filter box narrows the list, and a click selects the feature everywhere ([chapter 9, section 4](#c9-s4)).

### 14 · Status bar

- At the left: a small grey tip that changes every few minutes, replaced by messages ("Saved", "7 primers added…").
- A grey counter appears while an analysis has run for more than a second.
- At the right: where the cursor is (or the size of the selection) and the length of the sequence.

> With no file open, the window looks different: see [chapter 2](#chapter-2).

<a id="c1-s3"></a>

## 3. Good to know

- **Everything is undoable** ([chapter 3, section 5](#c3-s5)). Autosave keeps a recovery copy if the program stops ([chapter 2, section 5](#c2-s5)).
- **The layout is yours to change.** Split a pane (10), pick another view in it, or add a tab (5). View > Reset View Tabs brings the default back. Only a `.dnatelier` project saves your layout and tracks with the file.
- **Some things belong to the file, not the program:** hidden primers and sites, the display switches and the tracks.
- **Nothing leaves your computer** unless you use a feature that needs the network: NCBI import, structure download, update check (which also sends one anonymous count: the version number only).
- **Every table works the same way.** Click a column title to sort. Right-click a title to keep only some of its values, and a cell for *Show only X = V* / *Hide X = V* / *Show All Rows*. Right-click anywhere in a result table for **Copy Rows**, which copies the selected rows (all of them when none are selected) as tab-separated text with a header, ready to paste into a spreadsheet.

<a id="c1-s4"></a>

## 4. From the command line

Nothing in this chapter has a command of its own: the window, its panes and its tabs are the window.
The command line works on files instead, and [its chapter](#chapter-21) is the map.
<a id="chapter-2"></a>

# Chapter 2: Opening, creating and saving files

<a id="c2-s1"></a>

## 1. The empty window

When DNAtelier starts with no file, the window has the menus and a greyed toolbar, and nothing else.

![The DNAtelier window with no file open, with four numbered areas](images/empty_window.png)

- **1 · Menus.** All of them work, except the entries that need a file.
- **2 · Toolbar.** Greyed until a file is open. It holds:
    - 🔒 DNA and Circular
    - the search box
    - **⚙**, **◀** and **▶**
- **3 · The hint.** "Open a GenBank or .dna file (Ctrl+O)".
- **4 · The tip.** A small grey line in the status bar, changing every few minutes.

From here you can:

- press `Ctrl+O` to open a file
- press `Ctrl+N` to make a new sequence
- drag a file onto the window
- open Import > DNA > From NCBI…
- open the Welcome page (Help > Welcome)

<a id="c2-s2"></a>

## 2. The Welcome page

A page that opens over the window when the program starts.

![The Welcome page with 9 numbered areas](images/welcome_annotated.png)

**When it appears**

- At the first start of each day.
- At every start, if you tick **Show at every startup**.
- Any time, from Help > Welcome.
- From the command line: `DNAtelier --welcome`.

**What is on it**

- **1 · What is new.** The changelog of the version you run. **Full changelog…** opens every version.
- **2 · Recent files.** The last twelve files, pinned ones first, in bold.
    - Click a file to open it (the page closes).
    - Right-click for **Pin to the Top** / **Unpin**, or **Remove from the List**.
    - Hover for the full path. Two files of the same name differ by their folder.
- **3 · Open File…** The same as File > Open.
- **4 · New Sequence…** The same as File > New (see [section 4](#c2-s4)).
- **5 · Import from NCBI…** Search NCBI and open a record (see [section 1](#c20-s1)).
- **6 · Open the Demo Plasmid.** `pBAD30_eilR.gb`, a 5,936 bp plasmid, as a new *unsaved* file. Save asks where to write it, so the bundled copy is never overwritten.
- **7 · Check for Updates.** Asks GitHub for the latest release and shows the answer beside the button.
- **8 · Tip.** One tip per day. **Next tip** shows another.
- **9 · Links.**
    - User Guide
    - Keyboard Shortcuts
    - Citations
    - Report a Problem
    - Website

When there is an announcement, it is in a column on the right of the page. Nothing is fetched or sent by the page itself.

<a id="c2-s3"></a>

## 3. Open a file you already have

- **File > Open…** (`Ctrl+O`), then pick a file.
- **File > Open Recent**, the same list as the Welcome page (the first nine have a number key).
- **Drag and drop** one or several files onto the window.
- **Double-click** the file in your file explorer, once DNAtelier is set to open sequence files (Help > File Associations). If DNAtelier is already running, the file opens in it as a new tab.
- **The command line**: `DNAtelier file1.gb file2.fa`.
- **Import > DNA > Sequence File…** also opens a file.

Where the file opens:

- In the window if it is empty.
- Otherwise as a **new file tab** of the window (the default), listed in the window's **Files** side panel with View > Open Files > In a Side Panel, or in a **window of its own** with View > Open Files > In Windows of Their Own.
- A file that is already open is shown again instead of being opened twice.

<a id="c2-s4"></a>

## 4. Make a new sequence

File > New… (`Ctrl+N`), or **New Sequence…** on the Welcome page.

![The New Sequence dialog with 3 numbered areas](images/new_sequence_annotated.png)

- **1 · Name.** Up to 100 characters. It becomes the file name (`<name>.gb`) when you save.
- **2 · Sequence.** Optional. Paste bases; numbers, spaces and FASTA headers are removed. A problem (a letter that is not a base) is shown in red inside the dialog, and nothing you pasted is lost.
- **3 · Circular (plasmid).** Ticked by default; untick for a linear sequence.

The new sequence opens as an *unsaved* file (here if the window is empty, else as a new tab). Save asks where to write it.

<a id="c2-s5"></a>

## 5. Never lose your work

- **Unsaved changes.** Closing a file (or the program) with unsaved changes asks **Save / Discard / Cancel**.
- **Autosave.** Every minute DNAtelier writes a recovery copy of a file with changes. It never touches your file; only Save does.
- **Recovery.** If the program stopped, the next time you open that file it asks **Recover Changes** or **Discard Changes**. Discarding deletes the recovery copy; the file itself is not changed either way.

<a id="c2-s6"></a>

## 6. Save, and export a copy

**Save** (`Ctrl+S`) writes the file you opened, in the format you opened it in. **Save As…** writes a new one.
**Save as Project (.dnatelier)…** also keeps what a GenBank file cannot hold: your tracks, the primers and sites
you hid, the display switches and the pane layout.

The **Export** menu writes a copy and never touches the open file:

| Export | What it writes |
|---|---|
| Whole File > **GenBank (.gb)** | the sequence and every feature |
| Whole File > **DNAtelier Project** | the same, plus tracks, layout and what you hid |
| Whole File > **NCBI Submission (.fsa + .tbl)** | the pair of files `table2asn` turns into a submission |
| DNA > **FASTA** | the bases alone; a circular sequence carries `[topology=circular]` in its header |
| DNA > **FASTA of the Selection** | the selected bases alone (greyed out with no selection) |
| DNA > **Plain Text (Bases Only)** | the bases with no header at all |
| Features > **GFF3**, **BED**, **NCBI Feature Table (.tbl)** | the features alone; BED starts are 0-based |
| Protein > **CDS Translations**, **Translation of the Selection** | the proteins as FASTA |
| **Alignments (SAM)** | one entry per loaded BAM, written as SAM |
| Primers > **Primer Database**, **For Ordering** | your primers, as a list or as a supplier's order file |
| **Image of the Current Tab (SVG, PNG, TIFF)…** | a picture of the whole tab as you see it |

**Image of the Current Tab** asks for the format, the resolution (72 to 2400 DPI, 300 by default) and a size in
per cent, and offers **Include the pane headers** and **Light background**, which draws white paper and dark text
even when the program is dark. It warns you before making a very large picture. It is not the Alignment view's
*Export This Region as Image…*, which draws one region and its tracks ([the Alignment view](#c8-s8)).

**Quit** closes every window, and each one asks about its own unsaved work.

<a id="c2-s7"></a>

## 7. From the command line

- `DNAtelier-cli ncbi search|get QUERY [--db nuccore|protein] [--limit N] [--out FILE] [--allow-large]`: the only
  command that uses the network. `search` lists the matches; `get` writes the record. Say which words are sent
  before sending them.
- `DNAtelier-cli export FILE FORMAT OUT`, with FORMAT one of `genbank`, `fasta`, `gff3`, `bed`, `tbl`,
  `proteins`. A circular FASTA carries `[topology=circular]` in its header; BED starts are 0-based. The output
  file must not exist.
- `DNAtelier-cli split FILE [--out FOLDER]` and `DNAtelier-cli merge A.gb B.gb --out NEW.gb [--names A,B]`:
  a file of several records, taken apart or put together. Use these, never a text editor.
- A record of a multi-record file is addressed as `FILE#NAME` everywhere.
<a id="chapter-3"></a>

# Chapter 3: Editing and History

<a id="c3-s1"></a>

## 1. The window while you edit

Every change goes through the **sequence view**; the map, the features table and the other views follow at once. This picture has a few edits made, 60 bases selected and the History open.

![The DNAtelier window after a few edits, with 6 numbered areas](images/editing_annotated.png)

- **1 · 🔓 DNA.** The lock ([section 4](#c3-s4)).
- **2 · From / To.** The selection, as numbers ([section 1](#c6-s1)).
- **3 · The sequence view.** The cursor, the selection (blue) and the bases you type.
- **4 · The status bar.** Under a selection it shows the first and last base, the length, the GC content and the Tm.
- **5 · The History.** Every change, in plain words ([section 5](#c3-s5)).
- **6 · Go back to before this change.** Sends the file back to an earlier state.

<a id="c3-s2"></a>

## 2. Change the bases

Everything below replaces the selection, or works at the cursor if nothing is selected. Each action is **one undo step** (bases typed one after the other are shown as one row in the History).

- **⌨ Type** `A`, `C`, `G`, `T` or `N` (lower case is fine). Any other letter is refused with a message in the status bar: ambiguity codes (`R`, `Y`…) can only be pasted.
- **⌫ `Backspace`** deletes the selection, or the base before the cursor. **`Delete`** the base after it.
- **✂ Cut** (`Ctrl+X`) copies the selection, then deletes it.
- **📋 Paste** (`Ctrl+V`) puts the clipboard in place of the selection.
    - It accepts bases written with spaces, line breaks, numbers (a GenBank `ORIGIN` block) and a FASTA header line: all removed.
    - Letters that are not IUPAC codes stop the paste (`Not DNA, nothing pasted: …`); nothing is changed.
- **Features come along.** A copy made in DNAtelier carries the features inside it. Pasting it (in this file, another file, another window) adds them. Pasting plain text from another program adds bases only.
- **Copy Reverse Complement** (`Ctrl+Shift+C`) puts the other strand on the clipboard, with its features flipped onto it.
- **Features follow the edit.** Features after an edit move with their bases; the History names the features an edit changed, added or deleted.

### Edited bases are marked

Until you save, the sequence view shows **what you changed**, so you can check it before it is written.

![The sequence view after inserting GATC and deleting 6 bases, with 2 numbered areas](images/edited_bases_annotated.png)

- **1 · An insertion.** The new bases (`GATC`, and its complement `CTAG` below) are drawn in **blue** with a thin blue underline. Typed, pasted and replacing bases are all marked the same way.
- **2 · A deletion.** Nothing is left to colour, so a small blue **^** sits over the place where bases were removed (here, six bases that were just before it).
- **Replacing** a stretch marks the new bases in blue; the old ones are gone.
- The marks follow the bases: they move when you edit before them, and **Undo** removes them. If an Undo brings the sequence back exactly to the saved one, no mark is left.
- **Save** (or Save As) clears all the marks: from then on the file on disk and the window agree.
- The marks are blue, never yellow, so they cannot be mistaken for the yellow search hits ([chapter 4](#chapter-4)).
- For the exact words of each change, with its position and the bases, see the History ([section 5](#c3-s5)).

<a id="c3-s3"></a>

## 3. Circular or linear, and the origin

- **Circular** (toolbar, or Edit > Circular Sequence) says whether the sequence is a plasmid.
    - Unpress it to make the sequence linear. A box asks *just before which base* to break the circle: that base becomes base 1 (1 keeps the numbering). If the break cuts through features, they are named and you confirm; they stay as two-part features.
    - Press it again to join the ends.
- **Edit > Set Origin to Selection Start** (circular only) makes the first selected base (or the cursor) base 1. The features move with the bases.
- The **red bar** at the origin in the sequence view: click it to scroll endlessly through the origin.

<a id="c3-s4"></a>

## 4. 🔒 The DNA lock

- Toolbar button **🔓 DNA**, or `Ctrl+Shift+L`. Pressed (🔒), **no base can change**: typing, Backspace, Delete, Cut, Paste, making a sequence linear, moving the origin, and an Undo that would change bases are all refused with "The DNA is locked: unlock it…".
- **Features, primers and everything else stay editable.**
- The lock belongs to the file (it follows you from one record to another) and is saved in a `.dnatelier` project.

<a id="c3-s5"></a>

## 5. Undo, redo and the History

![One edit: the features move, the sites are found again, and a step is added to the History](diagrams/d2-edit.svg)

- **Edit > Undo** (`Ctrl+Z`) and **Redo** (`Ctrl+Y`) say what they will do: "Undo Inserted 4 bp at 301". There is no limit while the file is open. The title bar shows `*` until you save.
- **View > History** (`Ctrl+H`, or the **⧗ History** button) opens the History panel on the right (area 5 of the picture in [section 1](#c3-s1)). It reads the same undo steps, so it is the Edit > Undo list in full.

What the panel shows, from the top:

- *Opened pBAD30_eilR.gb*: the file as opened.
- One row per change, oldest first, in words:
    - `Inserted 4 bp at 301: GATC`
    - `Deleted 6 bp at 1,001–1,006: CCTTGA`
    - `TTCTGCGCGTAA > ATGCATGCATGC at 2,001` (a replacement of 12 bases or fewer shows both)
    - `Replaced 40 bp with 12 bp at 3,000`
    - `Pasted 120 bp at 3,001: …`, followed by `Added feature GFP` when features came along
    - `Typed 12 bp at 301: …`: bases typed one after the other are one row
    - `Made the sequence linear`, `Moved base 1 (broke the circle elsewhere)`
    - changes to the primer database, such as `Deleted primer oAC1`
- **▶ Current sequence** (bold): where you are now.
- Greyed rows after it: what you undid and can redo.

To go back:

- Select a row, then press **Go back to before this change**. The change and everything after it is undone. The first row's button reads **Back to the file as opened**.
- On a greyed row the button reads **Redo up to this change**.
- Or drag **▶ Current sequence** up (go back) or down (redo).
- A double-click on a row does the same as the button.

Good to know:

- The panel lists the last 300 rows; older steps are still undone by `Ctrl+Z`.
- A file with several records (multi-FASTA, multi-record GenBank) has **one** History for all of them; each row starts with its record's name.
- Undo and the History change what is in the window; the file on disk changes only when you save.
- While the DNA is locked, a step that would change bases is refused.

<a id="c3-s6"></a>

## 6. Other ways to change a sequence

These are in later chapters; each is one undo step.

- **Mutations written in HGVS** (`lacZ:D120A`, `o.1234G>C`): the KLD tool ([chapter 13](#chapter-13)). Also `DNAtelier-cli kld`.
- **Recode a CDS** for a codon usage table: Tools > Recode CDS… ([chapter 11](#chapter-11)). The bases change, nothing moves.
- **Insert a part or assemble pieces**: [chapter 13](#chapter-13).

<a id="c3-s7"></a>

## 7. From the command line

**No command edits a file freely.** The command line reads (`inspect`, `feature`, `region`) and builds edited
sequences through the batches, each of which writes a new file and never touches the one it read:

- `DNAtelier-cli region FILE.gb START END`: the bases of a stretch. On a circular plasmid START > END reads
  through the origin.
- Mutations written in HGVS (`lacZ:D120A`) become primers and an edited plasmid with `DNAtelier-cli kld`
  ([the assembly chapter](#chapter-13)).
- A cassette replacing a region: `DNAtelier-cli recombineering`. A gene recoded for another organism:
  `DNAtelier-cli codon`.

There is no command for the History: undo lives in the window.
<a id="chapter-4"></a>

# Chapter 4: Search

<a id="c4-s1"></a>

## 1. The search bar

In the toolbar, left of From / To. It is there while a file is open.

![The DNAtelier window after searching for ATGAGT, with 5 numbered areas](images/search_annotated.png)

- **1 · The search box.** Type, and the hits are found as you type. On the right, a counter ("1 of 5").
- **2 · ⚙ Options.** What the search looks for ([section 3](#c4-s3)).
- **3 · ◀ ▶ Previous / next hit.**
- **4 · The sequence view.** Every hit is highlighted, the current one is selected. A hit on one strand is marked on that strand only.
- **5 · The status bar.** Says what the current hit is: `ATGAGT  521–526 →`.

<a id="c4-s2"></a>

## 2. What you can look for

- **🧬 DNA**: `GAATTC`, `atgagt`, `TTGACA`.
    - Both strands are searched (a hit on the reverse strand shows `←`).
    - Spaces and case are ignored.
    - **IUPAC codes** work: `RGATCY` (R = A or G, Y = C or T, N = any…). A query of IUPAC letters shorter than 5 (`cat`, `SsrA`) is looked up as a **name** instead, so a short word is not taken for DNA.
- **🔬 A protein motif**: `HHHHHH`, `MKXXL`. One-letter code, `X` is any amino acid, `*` a stop. At least 3 letters (`ACDEFGHIKLMNPQRSTVWYX*`), and the **Translations** option must be on. It is looked up in the translations of the 3 frames of both strands, with the genetic code chosen in the toolbar's *Genetic code* box; the hit says its frame (`frame +2`).
- **🏷 A name**:
    - **A feature**: `araC`, `terminator`. Its label, gene, product, locus tag, protein id or note contains the text, case ignored. With **Feature details**, any value of any qualifier, and the feature's type.
    - **A primer**: its name finds where it binds (on by default).
    - **An enzyme**: `EcoRI` finds its sites. The name must be exact; with 3 letters or more, `Bsa` finds `BsaI`, `BsaAI`… An isoschizomer's name works too. Needs **Restriction sites** on.
    - **An item of a loaded track** (an annotation track, [chapter 8](#chapter-8)): its name.

A search can have several kinds of hits at once (`araC` finds the gene and the CDS, and the promoter if its name contains it).

<a id="c4-s3"></a>

## 3. The options

Click ⚙. The choices are remembered between sessions, and changing one searches again at once.

![The options of the search bar, with 8 numbered areas](images/search_options_annotated.png)

- **1 · Both strands.** Also finds the reverse complement of DNA. On by default.
- **2 · IUPAC codes.** `R`, `Y`, `S`, `W`, `K`, `M`, `B`, `D`, `H`, `V`, `N` in the query stand for several bases. On by default.
- **3 · Fuzzy: up to** 1 to 10 mismatches. Never more than a third of the query's length (a 6-base query gets at most 2). Off by default; a hit with mismatches says how many in the status bar.
- **4 · Translations.** Looks for a protein motif ([section 2](#c4-s2)).
- **5 · Feature details.** Looks in every qualifier of the features, not only their names.
- **6 · Restriction sites.** An enzyme's name finds its sites.
- **7 · Primers.** A primer's name finds where it binds. On by default.
- **8 · Where**:
    - **This sequence** (default).
    - **Selection only**: hits inside the selected bases. If nothing is selected the whole sequence is searched and the status bar says so.
    - **All sequences in this file**: every record of a multi-FASTA file (DNA only: names and protein motifs belong to the open sequence, and the status bar says so). A GenBank file with several records always searches all of them, unless you choose *Selection only*.

<a id="c4-s4"></a>

## 4. Protein motifs in the search bar

- In the search bar's ⚙ options, tick **Translations** ([chapter 4](#chapter-4), sections [3](#c6-s3) and [2](#c11-s2)). The table in use comes from Settings. Hits are labelled `<motif> (frame +N)`.

<a id="c4-s5"></a>

## 5. Reading the result

- **The counter** inside the box:
    - `3 of 12`: the 3rd hit is selected.
    - `12 hits`: there are hits but none is selected yet.
    - `No hits`.
    - `20,000+`: the search stops at 20,000 hits and the status bar says there may be more. Look for something longer or more specific.
    - `Searching…`, `Searching 3 / 24…`, `Press Enter`: see [section 6](#c4-s6).
- **Next and previous.** `Enter` or `F3` goes to the next hit, `Shift+Enter` or `Shift+F3` to the previous, counting from the cursor, and wraps round the end. With a stretch selected, a hit that is already selected is skipped; a bare cursor sitting on a hit counts it.
- **Going to a hit** selects it and scrolls every view to it (a feature is selected as a feature). A hit in another record of a file opens that record.
- **The status bar** shows the hit: `ATGAGT  521–526 →`, a mismatch count if any, and `in <record>` for a file search. A search with no hit says `'xxx' not found`.
- **Esc** clears the highlights and puts the cursor back in the sequence view. The highlights also go when the sequence is edited, since they would no longer be right.

<a id="c4-s6"></a>

## 6. Big sequences and whole files

- Up to 2,000,000 bases the search runs by itself 0.35 s after you stop typing.
- Above that, or with **All sequences in this file**, it waits for `Enter` (the counter says `Press Enter`). A file search runs in the background, the hits arrive record by record, and typing again or editing stops it.
- A long sequence is searched in the background too (`Searching…`).
- A query can be 5,000 characters long at most.

<a id="c4-s7"></a>

## 7. Other ways to find something

- **A position**: `Ctrl+G`, or the From / To boxes ([chapter 3](#chapter-3)).
- **A feature in the table**: the *Filter features…* box above the Features table narrows the list ([chapter 9](#chapter-9)).
- **Where a sequence is, with gaps and mismatches**: Local Align, `Ctrl+Shift+B` ([chapter 8](#chapter-8)). Its *Folder* scope asks "which of my plasmids carries this sequence?" over every file of a folder.
- **From the command line**: `DNAtelier-cli search FILE.gb QUERY` gives the same hits as JSON (primers of the database and of the file are searched too, where they bind, as in the window) (`kind`, `label`, `start`, `end`, `strand`, `mismatches`, and `feature_index` for a feature, usable as `#INDEX` in other commands).

<a id="c4-s8"></a>

## 8. From the command line

`DNAtelier-cli search FILE QUERY [--fuzzy N] [--single-strand] [--no-iupac] [--protein] [--details] [--enzymes]`

One JSON answer: `hits[]` with `kind`, `label`, `start`, `end` (1-based), `strand`, `mismatches`, and
`feature_index` when the hit is a feature. `--protein` looks for a protein motif in every reading frame;
`--enzymes` includes restriction sites. The search is read-only and changes nothing.
<a id="chapter-5"></a>

# Chapter 5: Settings, and where things are kept

<a id="c5-s1"></a>

## 1. Where the choices are

- **Tools > Settings…** (the last item of the Tools menu; no shortcut): one window with a page for every tool.
- **The ⚙ cog** in the header of each pane, beside the view picker: opens Settings **on the page of that view**. Its tooltip names the page (`Options of this view (Tools > Settings > Alignment)`).
- **Primers > Options…** opens the Primers page. The **Settings…** buttons in Detect Common Features and Plasmid Checkup open their own page.
- **The toolbar's Genetic code button** opens the genetic code list ([chapter 11](#chapter-11)).
- Also from a menu, and in Settings too (each follows the other): the theme and *Open Files* (View menu), *Keep /translation Up to Date* (Feature menu), the Features Database sources (its Sources menu). Not in Settings: API keys and logins ([section 6](#c5-s6)).

<a id="c5-s2"></a>

## 2. The Settings window

![The Settings window on the Primers page, with 5 numbered areas](images/settings_annotated.png)

- **1 · The page tree.** Pages come in four groups, and a group opens or folds when you click it:
    - **Views**: Alignment, Map, Protein, Sequence
    - **Annotations**: Features, Primers, Detect Common Features, Detect ORFs
    - **Tools**: Assembly, Digest, Local Align, PCR, Plasmid Checkup, Recombineering, Spacer Finder, Synthesis, Terminal
    - **General**: Interface, Genetic code, Display, History, Updates, Performance
- **2 · 3 · 4 · The options.** A page holding several tools' options draws a box for each (here **PCR conditions**, **Primer binding**, **Primer checks**). Hover a box for its tooltip. A box stops at its limits; the limits are not printed.
- **5 · Restore Defaults.** Puts the boxes of **this page** back to their defaults. It changes nothing until you press **OK**.
- **OK** saves every changed value and applies it at once. **Cancel** throws the changes away. There is **no Apply button and no search box**.
- A value that breaks a rule keeps the window open on its page with an explanation (see *Primer binding* below). When OK corrects a value for you, a box lists what it changed.
- **Pages with nothing to set** say `No options for this tool.` Some point to another page: Sequence and Map use **Display**; Protein and Detect ORFs use **Genetic code**; Spacer Finder uses **Primers**. Their **Open …** button jumps there.

<a id="c5-s3"></a>

## 3. The Primers page

- **PCR conditions** (used for every Tm): **Na⁺/K⁺** 50 mM, **Mg²⁺** 1.5 mM, **dNTPs** 0.6 mM, **Primer** 50 nM.
- **Primer binding** (where a primer is said to bind, [chapter 10](#chapter-10)):

| Setting | Default | Limits |
|---|---|---|
| 3′ bases compared | 15 nt | 8–30 |
| Of which exact at the 3′ end | 3 nt | 1–30 |
| Mismatches allowed | 2 | 0–29 |
| Minimum Tm of a site | 40 °C | 0–100 (0 = none) |
| Show only the best binding site by default | off | |
| Primers list: a primer's sites along the sequence (else the best first) | off | |
| 3′ check: bases | 12 nt | 6–20 |
| 3′ check: mismatches | 0 | 0–3 |
| Also check a genome | on | |
| Genome file | empty | **Browse…** (FASTA or GenBank) |

    - The exact 3′ bases cannot exceed the bases compared, and the mismatches allowed cannot exceed the difference of the two: OK lowers them and says so.
    - With *Also check a genome* on and a file name that does not exist: `There is no file '…'. Browse for the genome (FASTA or GenBank), or clear the box for none.` An empty box means no background genome (the toolbar's **Background genome** box sets the same thing; [chapter 10, section 6](#c10-s6)).
- **Primer checks** (the ✓ ? ✗ of the primer lists, [chapter 10, section 2](#c10-s2)): one box for each limit, with the defaults of that chapter's table: **Tm ✓ from / up to**, **Tm ? within this much outside**, **GC ✓ from / up to**, **GC ? within this much outside**, **3′ clamp ✓ at least / at most**, **Hairpin ✗ below**, **Self-dimer ✗: 3′ end below** and **anywhere below**.

<a id="c5-s4"></a>

## 4. The other pages

- **Alignment**: how reads are coloured and flagged (the table is in [chapter 8, section 5](#c8-s5)).
- **Detect Common Features** ([chapter 9](#chapter-9)):

| Setting | Default | Limits |
|---|---|---|
| Minimum DNA identity | 95 % | 70–100 |
| Minimum protein identity (CDS) | 90 % | 50–100 |
| Ignore parts shorter than | 15 bp | 6–100 |
| Also search with pLannotate (when installed) | on | |

Above the table, a tick for each source of the Features Database (all on): a source left off is not searched, here or by the Plasmid Checkup. The same ticks as the Sources menu of the Features Database tab.

- **Local Align**: **Time limit for one search (0 = none)**, 0 s, up to 3,600 s. When it is reached, the places with the fewest seeds are left out and a warning says how many. A Folder search applies it to each file.
- **Plasmid Checkup**:

| Setting | Default | Limits |
|---|---|---|
| Predict promoters, terminators and RBS from motifs | on | |
| Use library parts (Detect Features) | on | |
| Predicted promoter: minimum score | 10 | 8–13 |
| Predicted terminator: minimum stem score | 18 | 12–40 |
| RBS within | 20 bp of the start codon | 5–50 |
| Predict only in sequences up to | 300 kb | 10–10,000 |

- **Interface**: **Theme** (System, Light, Dark; also View > Theme), **Open files** (In tabs, In a side panel, In windows of their own; also View > Open Files), **Show the start page at every startup** (off: once a day; also the box on the start page).
- **Genetic code**: the table, **Allow alternative start codons**, **Show the genetic code in the toolbar** and the **Codon usage table** ([chapter 11, section 4](#c11-s4)); under **Saving GenBank files**, **Keep /translation up to date** (on; also the Feature menu).
- **Display**: **Show a feature's name after hovering it for** 0.3 s (0.1–2.0), in the Sequence, Map and Alignment views.
- **Updates**: ☑ **Look for a new version when DNAtelier starts (once a day), and send one anonymous count**. It asks GitHub for the latest release and sends the project's counter the version number, nothing else (no sequence, name or ID; see PRIVACY.md). **Help > Check for Updates…** always works.
- **Performance**: **CPU cores DNAtelier may use**, for the analyses that use several cores (Local Align, Folder Search). The default is one less than your processor has, at most 8.
- **No options** (nothing to set): Features, Map, Sequence, Protein, Detect ORFs, Assembly, Digest, PCR, Recombineering, Spacer Finder, Synthesis, Terminal, History.

<a id="c5-s5"></a>

## 5. Outside the Settings window

- **View > Theme** and **View > Open Files**: the same choices as the Interface page.
- **Per file** (not settings): see [chapter 1, section 3](#c1-s3).
- There is no language or units setting.

<a id="c5-s6"></a>

## 6. Keys, logins and setup

- **NCBI API key**: entered in the Import from NCBI window ([chapter 2](#chapter-2)). Letters and digits only; an empty key forgets it.
- **IDT login** (the Synthesis tool): entered in that tool.
- Both are kept in the **computer's secure store** (Windows Credential Manager, macOS Keychain, or Secret Service / KDE Wallet), never in a file. With no secure store available, the key is kept only until DNAtelier closes, and the window says so.
- **Help > Run Setup Again…**: choose again whether DNAtelier appears in "Open with" for sequence files (Windows), how many CPU cores it may use, whether to set up pLannotate and the Terminal's tools now (several hundred MB), and whether to install ViennaRNA for the Synthesis tool's calculator. Nothing changes until OK.
- **Help > File Associations…** manages which sequence files open with DNAtelier.

<a id="c5-s7"></a>

## 7. Where it is stored

![What is kept where between sessions](diagrams/d5-storage.svg)

- **The data folder**: `%APPDATA%\DNAtelier` on Windows (or the folder named by the `DNATELIER_DATA_DIR` variable). There is no menu entry that opens it, and no "reset everything": to start again, close DNAtelier and delete or rename the file you want to reset.
- Three files, each for one kind of thing:
    - **`settings.ini`**: every choice you make, in Settings or in a menu (the theme, Open Files, Keep /translation Up to Date), written as `<tool>/<key>` with the value (plus a format number).
    - **`window.ini`**: what the interface remembers (window size, column widths, a dialog's last choices, the updater's last check, your answer to the file-association question).
    - **`recent.ini`**: recent files, recent background genomes and the Terminal's commands.
- Beside them: `primers.tsv`, `parts.tsv` (your databases, chapters [5](#chapter-9) and [6](#chapter-10)), `enzyme_inventory.json`, `genetic_codes/` and `codon_usage/` (your codes and tables), `autosave/`.
- **The local folder**: `%LOCALAPPDATA%\DNAtelier` on Windows (the same folder as the data folder on macOS and Linux): what is downloaded or belongs to this computer only, so it does not travel with a roaming profile: `genomes/`, `ncbi/`, `structures/`, `update/`, `logs/`, `vendor/`. Deleting it loses nothing that cannot be downloaded again.
- **A value out of range** (a hand-edited file) is brought back: a number into its limits, an unknown choice to the default, unreadable text to the default. A tool cannot be broken by editing `settings.ini`.
- **Help > Troubleshooting > Open Log Folder** opens `logs/`.

<a id="c5-s8"></a>

## 8. The Help menu

- **Keyboard Shortcuts…** (`F1`): a tab for the menus, then one tab for each panel.
- **Citations…**: the papers behind the calculations (chapters [6](#chapter-10) and [8](#chapter-15) mention them).
- **About and Licence…**: the version, the Qt version, and the licence — AGPL-3.0, with no warranty of any kind.
- **Tutorial**: opens the [tutorial](#chapter-0) in your browser (the guide that came with the program, so it works offline) and the tutorial plasmid as a new unsaved file.
- **Welcome…**: the start page again, with the recent files and the running version's changes.
- **Website**: opens the DNAtelier website in your browser: the downloads, what the program does, and this guide.
- **Report a Problem…** and **Request a Feature…** open a prefilled form in your browser. Nothing is sent until
  you send it, and nothing of your sequences goes into it.
- **Troubleshooting**:
    - **Open Log Folder**: the folder of the log file.
    - **Copy Diagnostics**: the version, the system and the last lines of the log, on the clipboard. No sequences.
    - **Self-Test…**: a table of checks with **Run All**; each row ends ✓ or ✗ with the time it took and a message.
    - **Performance Timings…**: the last, mean and longest time of the last 50 runs of each measured step.
- **Check for Updates…**: the new version's notes, then **Install and Restart** (it downloads, checks and swaps
  the program, asking about unsaved work first), **Later**, or **Skip This Version**.
- **File Associations…**: which extensions open in DNAtelier, with **Register**, **Remove Registration** and
  **Open Windows Settings**.
- **Run Setup Again…**: the first-run setup, to install or repair the optional tools.
- There is no Changelog entry: the start page shows the running version's changes, and links to the whole file.

<a id="c5-s9"></a>

## 9. Good to know

- A change made in Settings applies **after OK**, to every open file; the primer lists are matched again.
- The settings are **not saved in a file or project** (except the genetic code, which a `.dnatelier` project carries). Two people sharing a file do not share these choices.
- Some in-app text is out of date: the Updates tooltip says *Tools > Check for Updates*, which is **Help > Check for Updates…**.
- Features, History and several tools have no options at all, by design: what they offer is in the windows themselves.

<a id="c5-s10"></a>

## 10. From the command line

- **There is no `DNAtelier-cli settings` command.** The commands read the saved settings and say so.
- Each JSON answer has a `settings` block: `pcr_conditions`, `genetic_code_table`, `codon_usage_table`, `primer_binding` (seed, exact 3′, mismatches, minimum Tm), `primer_checks`, and for `annotate` and `checkup` their thresholds. Each value has a `source`: `default`, `saved in DNAtelier`, or `command line` (and `min` and `max` where the window has them). A batch also writes the block to `settings.json` in its output folder.
- **A value given on the command line is for that run only**, never saved. One beyond the window's limits is used as given, with a warning: `<name> = <value> is outside what DNAtelier's windows accept (<min> to <max>): it is used as given, and the result is your responsibility.`
- To fix a choice for several runs, change it in Settings (or pass the same flag each time).
- The recipes (`DNAtelier-cli skills show <name>`) say which flag overrides which setting.

<a id="part-2"></a>

# Part 2 — View by view

<a id="chapter-6"></a>

# Chapter 6: The Sequence view

<a id="c6-s1"></a>

## 1. Place the cursor and select

A **cursor** (a thin line between two bases) is where typing goes. A **selection** (a stretch of bases, shown in blue) is what Cut, Copy, Delete and typing act on.

- **With the mouse**:
    - Click between two bases: the cursor.
    - Drag, or `Shift`+click: the selection. Dragging past the top or bottom edge scrolls.
    - Click a feature or a primer: selects it (see [chapter 9](#chapter-9)).
- **With the keys**:
    - Arrows: move the cursor one base or one row.
    - `Home` / `End`: the start / end of the row. With `Ctrl`: the first / last base.
    - `Page Up` / `Page Down`: one screen.
    - `Shift` with any of these extends the selection.
    - `Ctrl+A`: the whole sequence.
- **With numbers**:
    - **From** and **To** in the toolbar show the selection (1-based, both ends included, `1,204`). Type in either box and the selection follows as you type. The mouse wheel over a box changes its number (`Shift`: by 10, `Ctrl`: by 100).
    - `Ctrl+G` (Go to Position): type a base number and the cursor goes there.
- **On a circular sequence** a selection may run through the origin: From larger than To (`5,900` to `40`) selects the end and then the start.

<a id="c6-s2"></a>

## 2. The menus of the sequence view

Right-click, or press the `Menu` key (or `Shift+F10`) with the cursor in the view.

- **On empty space**:
    - Cut
    - Copy
    - Paste
    - Select All
- **On selected bases** (headed "60 bp selected"):
    - Cut, Copy, Paste, Select All
    - Copy Reverse Complement
    - Add Feature… ([chapter 9](#chapter-9))
    - Add Primer (F) and Add Primer (R), then Design Primers for This Sequence… ([chapter 10](#chapter-10))
    - Test Synthesis…
    - Translate (opens the Protein view on the selection)
    - Isolate as New Sequence: the selection, with the features it holds, becomes a new linear unsaved file in a new window
- **On a feature or a primer**: their own menus (chapters [5](#chapter-9) and [6](#chapter-10)).

Items that change the bases are greyed while the DNA is locked.

<a id="c6-s3"></a>

## 3. Translation on the sequence

- A **CDS** feature shows its protein under its arrow: one letter per codon, small ticks between codons, **stops as red blocks**. One-letter codes only.
- **Display panel** switches:
    - **CDS translations** (on by default)
    - **3-frame translation** (off). The label turns to `3-frame translation · Table 11` when the code is not table 1. Shortcut `Ctrl+Shift+T` (a hidden action: it is not in the View menu).
- **Right-click a CDS** (Sequence, Map, Alignment view or Features table):
    - **Copy Translation**: the protein **without its final stop**, to the clipboard (`Translation of <label> copied (N aa).`)
    - **Show Translation** (checkable, per CDS; greyed when *CDS translations* is off). With several features selected: `Show Translation (N CDS)`.
- **How a CDS is read**: its own `/transl_table` always wins over the setting; `/codon_start` (1–3) and simple `/transl_except` (such as selenocysteine) are honoured. A first codon that is a start codon of the table is drawn **M** when the 5′ end is complete. When DNAtelier cannot follow an annotation, it draws the CDS plainly and says `translation not reproducible: <why>` in the hover and in the Protein title.
- **Hover a CDS**: name, location, `N bp (N/3 aa)`, qualifiers and the note.
- **Select bases > right-click > Translate** opens a Protein tab on that stretch.

<a id="c6-s4"></a>

## 4. From the command line

- `DNAtelier-cli region FILE.gb START END`: the bases you would have selected (1-based and inclusive;
  START > END reads through the origin of a circular plasmid).
- `DNAtelier-cli feature FILE.gb NAME`: a feature's bases in its own direction, and the protein of a CDS.
  NAME is a label, case ignored, or `#INDEX`.
<a id="chapter-7"></a>

# Chapter 7: The Map view

<a id="c7-s1"></a>

## 1. What the map shows

The Map view draws the whole sequence at once: a **circle** when the file is circular, a **line** when it is not.

![The Map view of a plasmid](images/map_view.png)

- **The name and the length** in the middle, so a picture of the map says which plasmid it is.
- **The backbone**: the circle, or the line. The scale around it is marked every round number of bases.
- **The features**, as coloured arcs with an arrow head at their 3′ end, so the strand is visible at a glance.
  A feature that does not fit beside its neighbours is moved to a **lane** further in.
- **The names**, written beside the features they belong to. When two names would overlap, the longer feature
  keeps its label: the map stays readable instead of complete.
- **A note when the map is crowded**: *12 small features not shown (enlarge the map to see more)*. Give the pane
  more room, or hide a type of feature in the Display panel, and they come back.
- **The selection**, as a highlighted stretch of the backbone, and **the cursor**, as a mark across it. Both are
  shared with every other view, so a gene picked here is picked everywhere.
- **Primers** as arrows and **restriction sites** as marks, when those switches are on.

What the map draws is what the Display panel allows: see [the Features view](#c8-s4).
<a id="c7-s2"></a>

## 2. Moving around

A **circular** map always shows the whole plasmid: there is nothing to scroll to, so the wheel does nothing.

A **linear** map can be zoomed, because a chromosome does not fit on one line:

| What you do | What happens |
|---|---|
| Wheel | Zoom in or out, around the base under the pointer |
| `Shift`+wheel, or a sideways wheel | Pan by a tenth of the view |
| Middle-button drag | Pan, with the hand cursor |
| The slider at the right edge | The same zoom; **＋** and **−** step it |

The map's zoom is its own: zooming here does not change the letter size of the Sequence view, and the two can
show different stretches of the same file.

> Clicking a base in the map scrolls the Sequence view to it, which is the quickest way to cross a long sequence.
<a id="c7-s3"></a>

## 3. Clicking on the map

- **Click a feature** to select it, in every view at once. **Double-click** it to open its dialog.
- **Click the backbone** to put the cursor there; **drag** along it to select a stretch. The Sequence view
  scrolls to what you picked.
- **Click a primer arrow** to select the primer; `Shift`+click adds it to the selection.
- Where a restriction site is drawn over a primer, the **site wins the click**, as it does in the Sequence view.
- **Right-click a feature** for its menu: Edit, Delete, Hide, and for a CDS, Copy Translation, Show Translation
  and Recode CDS…. **Right-click a selection** for the same menu the Sequence view offers.

Nothing on the map changes the bases. To edit, work in the Sequence view.
<a id="c7-s4"></a>

## 4. A file with several chromosomes

A file holding more than one record (a genome of several replicons or chromosomes, a multi-FASTA, a multi-record
GenBank) lists them above the map, one line each with a bar as long as the record and its size, and the map draws the
one that is open. This list is the one way to choose a record: the toolbar has no Sequence drop-down.

- **Click a line** to open that record. The whole window follows: every view, the search bar and the tools.
- **Filter** with the box above the list: the records whose name has your text (any case) stay. Typing anywhere over the
  list goes to the box. `Up` / `Down` move a highlight, `Enter` opens it (the first match when none is highlighted), `Esc` clears.
- **Sort** (the button beside the box): **File order** (the default), **Natural** (chr2 before chr10) or **Size**
  (largest first). It only changes how the list is shown, never the file. Also Settings > Sequence list.
- **Placed chromosomes and other sequences.** Names such as `chr1`…`chr22`, `chrX`, `chrY`, `chrM` (or `1`…`22`, `X`, `Y`, `MT`)
  are listed first. The others (unplaced, alt, random and decoy contigs: a human genome file has about 700) are under one line,
  **Other sequences (N)**, which a click opens or closes. They start closed when the file has more than 30 records,
  and are never hidden: a filter that matches one opens the line. Which names count as placed is a setting (Settings > Sequence list).
- **Drag a line** to reorder the records, in a list that is the file's own order (File order, no filter, no
  group). Dragging past the edge of the list scrolls it.
- **From any view**: `Alt+Down` / `Alt+Up` open the next / previous record in the list's order (wrapping round), and
  `Ctrl+K` (**Go to Sequence…**) opens a small filtered list with the sizes. Coming back to a record puts back its selection
  and the map's zoom.
- **Right-click a line** for: **Open**, **Move Up**, **Move Down**, **Export as GenBank (.gb)…** (that record
  alone), and **Remove from File…**.

The order you set by dragging is the order the file is written in when you save it.
<a id="c7-s5"></a>

## 5. From the command line

The map has no command. For what it draws, `DNAtelier-cli inspect` lists every feature, and
`DNAtelier-cli print` draws a region of a sequence with its tracks ([the Alignment view](#chapter-15)).
<a id="chapter-8"></a>

# Chapter 8: The Alignment view

<a id="c8-s1"></a>

## 1. What this chapter covers

- **The Alignment view**: a genome-browser style pane, with the sequence at the top and **tracks** under it: reads, coverage, variants, annotations, signals.
- **Tracks**: files that sit *beside* the sequence (BAM, BED, GFF/GTF, VCF, bigWig, bigBed, bedGraph) and are not part of it.
- **Local Align**: line up a pasted sequence against yours (finds pieces, inversions, deletions).
- **Multiple alignment**: line up several sequences (clones, homologues) column by column.

<a id="c8-s2"></a>

## 2. Opening the Alignment view

- Pane view picker: **Alignment** (Views column). Or **Ctrl+Shift+G** (View > Alignment View, a hidden action).
- It opens by itself when you load a track or when Local Align finds hits.
- The ⚙ cog opens **Tools > Settings > Alignment**; the **?** at the right end of the locus row opens the legend (the pane's own ? opens the quick guide).

![The Alignment view with a BAM loaded, 8 numbered areas](images/alignment_view_annotated.png)

- **1 · The toolbar.**
    - ▢ shows or hides the Tracks panel (2).
    - **Locus box**: type `12,000-15,000` (select and zoom), `12000` (go there) or a name (feature, primer, track item), then `Enter`.
    - **−** / **+**: zoom out / in (×2).
    - **Whole Sequence**, **Selection**: zoom to all, or to the selection.
    - ⠿ thin guide lines under the tracks (on by default).
    - **?** the legend: a drawing and a line for every colour and mark of the view (coverage, variants, reads, then the read colours by pair or by strand, folded when not in use, and the other tracks), with the thresholds in use.
- **2 · The Tracks panel** ([section 7](#c8-s7)).
- **3 · The overview and the ruler.** Both stay at the top while the tracks scroll.
    - The overview is a bar with a blue window on it: click or drag to jump.
    - The ruler counts in bp, then kb, then Mb. A dashed box on it shows what the Sequence view shows.
- **4 · The built-in rows**, in a group named *Sequence* ([section 4](#c8-s4)).
- **5 · Coverage** of a BAM file, with the peak depth (here `37×`) at the left.
- **6 · Variants**: where the reads differ from your sequence ([section 5](#c8-s5)).
- **7 · Reads**: one bar per read.
- **8 · The status bar**: the range shown, the pointer position, the selection, messages, and a grey hint.

<a id="c8-s3"></a>

## 3. Moving around

- **Scroll wheel**: scrolls the tracks up and down.
- **`Ctrl` + wheel**: zoom at the pointer.
- **`Shift` + wheel**, or a sideways wheel: pan.
- **Drag**: pan. **`Shift` + drag**: select bases. **Click**: place the cursor. **Double-click**: zoom in.
- **Click a feature, primer, read, variant or hit**: select it; its details appear in the status bar.
- **`Shift` + click a primer** with a primer on the other strand selected: selects the product.
- **Drag the thin line under a track**: make it taller or shorter. Click a group's header line to fold it.
- A thin **pointer line** follows the mouse with the position, or the signal value over a signal row.
- The deepest zoom is 40 bp. The selection is shared with the other views: selecting here moves the Sequence view.
- **Right-click** gives the menus of the thing under the pointer (feature, primer, read, variant, track, group, ruler). On a selection: **Highlight Selection…**, **Recap Tracks Here…**, **Export This Region as Image…** ([section 8](#c8-s8)).

<a id="c8-s4"></a>

## 4. The rows that are always there

- **Bases**: letters when zoomed in far enough, a line otherwise. Pinned.
- **Features**: your features. Pinned.
- **Primers**: only when the file has primer sites.
- **Query hits**: only after a Local Align with hits ([section 1](#c16-s1)).
- **GC %**: hidden by default; 20–80 % with a dotted line at 50 %.
- One or more rows for every track you load.
- With more than **2,500 items** in view, an annotation track turns into a density plot (bars).

<a id="c8-s5"></a>

## 5. Reads (BAM files)

- **Load**: **Import > Tracks > Track File (GFF, GTF, BED, bigWig, bedGraph, VCF, BAM)…** and pick the `.bam`.
- The file must be **sorted by position** and have an index (`.bai` or `.csi`); if there is none, DNAtelier builds one beside the file (in memory if the folder is read-only). Otherwise: `sort it with samtools sort first`. Only BAM is read (no CRAM or SAM). Unmapped, duplicate and failed reads are ignored; at most **20,000 reads** are decoded per window.
- A BAM gives **3 rows**: *name* (coverage), *name variants* and *reads*.
- Reads are drawn only when the view is narrower than **30,000 bp** (a setting); wider views show coverage, with `Zoom in under 30 kb to see reads`.
- **Coverage**: wide views use block totals (`Computing coverage…` once, in the background); narrow views are exact. The bar is split by base colour where more than **20 %** of the reads differ from your sequence. Scale: linear, log2, log10 ([section 7](#c8-s7)).
- **Reads**:
    - **Mismatch**: a small mark in the base's colour (A green, C blue, G orange, T red).
    - **Insertion**: a thin purple bar; 10 bp or more is a wide outlined bar with `+N`.
    - **Deletion**: a gap with a line through it.
    - **Clipped ends** (10 bases or more that the aligner did not align, soft or hard clipped): the read is not made longer; its end fades to the same orange as `N reads break here` in the variants row. Hover a read: the tooltip gives `clipped 30 left, 12 right`, with `(hard)` when the clipped bases are not in the file. *Show clipped read ends* in Settings turns the fade off.
    - Reads with `MAPQ 0` are faded.
    - Over 20 lanes the row says `more reads than shown: drag the line under the reads down` (the picture shows it).
    - **Hover a read**: its details in a tooltip. **Click a read**: its span is selected, and the status bar gives `name  start–end (+/−)  MAPQ n  [mismatches, insertions, deletions]  [insert size]  [clipped ends]`.
- **Colour reads by** (Settings > Alignment):
    - **Pair orientation & insert size** (default):
        - grey: normal pair, or a single read
        - red: insert larger than expected; blue: smaller
        - teal: both forward; indigo: both reverse; green: outward
        - orange: mate on another sequence
        - purple outline: mate unmapped
    - **Strand**: pink forward, blue reverse. **None**.
    - The expected insert size is taken from the reads when 100 or more proper pairs are in view, else from the settings (50 to 1,000 bp).
- **The variants row** (`Scanning the reads…`):
    - A **consensus change**: at least **80 %** of the reads, and at least **5** reads deep, disagree with your sequence. It is a solid box, and a red ▾ above the coverage at any zoom.
    - A **variant**: a minority of at least 20 %, drawn faded with its share.
    - Labels: `C>A`, `−3 bp`, `+A`. Deletions are grey, insertions purple.
    - Orange `N reads break here`: reads stop matching there (an insertion, inversion or rearrangement edge). Red hatched `no reads, N bp`: nothing covers it.
- **Using a change** (right-click it):
    - **Change the Sequence to Match**: writes it in, one undo step each (greyed when locked, or when it is a break, an uncovered stretch or an unsettled insertion). After an insertion or deletion, the track no longer lines up: map the reads again.
    - **Annotate This Variant**: adds a `variation` feature with a note `N of M reads (P %) in <file>`.
    - On the row: **Apply All Consensus Changes to Sequence (N)**, **Annotate All Consensus Changes (N)**.
- **Settings > Alignment**:

| Setting | Default | Limits |
|---|---|---|
| Show reads when zoomed under | 30,000 bp | 1,000–1,000,000 |
| Colour coverage where reads differ above | 20 % | 1–100 |
| Show clipped read ends | on | on / off |
| Flag as consensus change above | 80 % | 1–100 |
| Minimum depth to flag | 5 reads | 1–10,000 |
| Minimum base quality counted | 13 | 0–60 |
| Minimum mapping quality counted | 0 | 0–60 |
| Smaller / larger than expected insert | 50 / 1,000 bp | 0–100,000 / 0–1,000,000 |

- **Export > Alignments (SAM)** writes a loaded BAM back out as plain SAM (whole file).

<a id="c8-s6"></a>

## 6. Other tracks

- **Same menu**: Import > Tracks > Track File…. Pick several files at once: a group is made named after their folder. Dropping a file on the window opens it as a *sequence*, not a track.
- **Kinds**:
    - **GFF / GTF**: asks which feature types to import, and whether to keep *Colour* and *Note*.
    - **BED, VCF, bigBed**: no questions. A VCF item is named `ID REF>ALT`, and its REF bases are checked against your sequence.
    - **bigWig, bedGraph, wig**: signal tracks.
    - **BAM**: [section 5](#c8-s5).
- **Which sequence of the file?** Names are matched ignoring case and a `chr` prefix. If none match you are asked.
- **Warnings, not refusals**: different sequence name, items beyond the end, VCF bases that do not match, a different length, skipped lines. The track loads anyway: check that it is the right file.
- A linear sequence with items across the origin offers **Make Circular and Re-import**.
- A row with an existing name becomes `name (2)`.
- Items use their file's own colours (BED `itemRgb`, GFF `color=`) unless you chose a colour.
- **Track hubs** (UCSC): **Import > Tracks > Track Hub (UCSC)…**.
    - Type a hub address (`https://…/hub.txt`) or pick a folder holding `hub.txt`, then **Read**; choose the genome.
    - A tree lists the tracks, all ticked. **Only bigWig and bigBed** are read; the others are listed as `not read`.
    - **Show the tracks on the open file**, or **Import the hub's genome with the tracks** (a new tab, saved as a new `.dnatelier`; the download size is shown first).
    - **Copy the files to:** a folder (required for a remote hub). Files copy 4 at a time, with a ✕ each, and **Retry Failed**.
    - Tracks the hub hides load hidden: tick them in the Tracks panel.

<a id="c8-s7"></a>

## 7. The Tracks panel and track menus

- Two tabs: **Tracks** and **Regions** ([section 8](#c8-s8)). Filter box, **Select All**, a count (`12 tracks · 3 selected`).
- **Show**, **Hide**, **Fit All Vertically** (every shown track at most its natural height).
- Each row has an 👁 eye (click to show or hide; on a group, all of it), a colour swatch, the file type and a 📌 pin (a pinned row stays at the top while the others scroll).
- **Click** a track scrolls to it. **`Ctrl`/`Shift`+click** selects several. **`F2`** renames the label (the file keeps its name). **Drag** reorders, or drops into a group. One level of groups.
- **Clicking a track name in the view does nothing.** (Some in-app help still says it hides the track.)
- **Right-click** a track, in the panel or in the view. It acts on every selected track. Menus:
    - **Hide / Show**, **Pin Track**, **Rename…**
    - **Display**: **Expanded**, **Condensed**, **Dense**, **Height…** (6–4000 px), **Reset Height**
    - **Scale** (coverage and signals): **Linear**, **Log2**, **Log10**
    - **Signal**:
        - **Draw As**: Bars, Line, Heatmap
        - **Value per Pixel**: Mean, Highest
        - **Range**: Automatic, Shared with Its Group, **Fixed…**
        - **Regions Above Threshold…**: a **threshold**, a **minimum length** and the **largest gap** that is
          bridged, over the selection or the whole sequence. It writes the stretches that pass as features or
          as highlights.
        - **Overlay in One Row (N)** of several signals, and **Separate the Overlaid Tracks**
    - **Colour**: **Choose…**, **Light to Dark over These Tracks…**, **Back to Their Own Colours**
    - **Items** (annotation tracks): **Next Item**, **Previous Item**, **Export Items as BED…**, **Copy to Features…**
    - **Group**: **Move to Group**, **Remove from Its Group**, **Group by Name…** (by the first 1–6 parts of the names), **Rename Group…**, **Ungroup**
    - **Remove from This Window…**: the files are not touched; **it cannot be undone**. File > Remove Tracks… removes them all.
- **Copy to Features…** turns track items into real features of your sequence: choose the scope (whole sequence, shown, selection, highlighted regions), the feature type (default `misc_feature`, `CDS` for a name ending in `_cds`), and where the item's name goes. One undo step; items already there are skipped and counted.

<a id="c8-s8"></a>

## 8. Regions, recap and images

- **Highlight**: select bases, right-click > **Highlight Selection…** (a name and a colour). Bands run across every track. **Highlight This Item** does the same for a track item.
- The **Regions** tab lists them (Name, Start, End, Length). Double-click goes there; buttons: **Recap**, **Colour…**, **Delete**, **Import…** (a BED file), **Export…** (a BED file).
- **Recap Tracks Here…** / **Recap**: one table for the region, per track, with Items, Mean, Min, Max, Sum, Details; group rows give the mean. A box adds the value at every base (regions up to 1,000 bp). **Copy**, **Export CSV…**.
- **Export This Region as Image…**: SVG or PNG (1600 px wide by default) of the tracks as shown, for one span.

<a id="c8-s9"></a>

## 9. Good to know

- **Tracks are not edited here.** There is no way to edit, delete or add an item of a track file, and DNAtelier never writes a track file back.
- **Tracks do not follow your edits.** Insert or delete bases and the track items and reads stay where they were, so they are off by that many bp. Map the reads again after changing the sequence.
- **Tracks are kept only in a `.dnatelier` project** (File > Save as Project (.dnatelier)…): their order, groups, colours, names, display, heights and highlights. The track *data* is not copied in: the project stores the path. If a file moved, DNAtelier looks for it beside the project, and warns about those it cannot find. A GenBank file keeps none of it.
- The in-app shortcut list and help still say the wheel zooms and a click on a track name hides it. The real behaviour is in [section 3](#c8-s3).
- The Alignment view keeps its own window settings (panel open, width, guides); the view's range is not saved.

<a id="c8-s10"></a>

## 10. From the command line

- `DNAtelier-cli variants PLASMID.gb READS.bam [--seqid NAME] [--min-depth N] [--variant-pct N]
  [--consensus-pct N] [--min-baseq N] [--min-mapq N] [--apply NEW.gb]`: `variants[]` with `position`, `kind`
  (snp, del, ins, clip, gap), `reference`, `alternative`, `reads`, `depth`, `fraction`, `level`, `can_apply`.
  `--apply` writes the consensus changes to a new file. A BAM with several references needs `--seqid`.
- `DNAtelier-cli recap SOURCE [START..END] [--track FILE]… [--regions FILE.bed] [--per-base] [--tsv]`: what every
  track holds at a place.
- `DNAtelier-cli print SOURCE START..END OUT.svg|.png|.tif [--track FILE]… [--width 1600]`: the same region as a
  picture.
- `DNAtelier-cli track-features GENOME TRACK [START..END] --out NEW.gb [--type KIND] [--name-in FIELD]`: a track's
  items written as features of the sequence.
- `DNAtelier-cli signal-regions SIGNAL --threshold T [--min-length N] [--gap N] [--seq NAME] [--region START..END]
  [--out FILE.bed]`: where a signal stays above a value.
- `DNAtelier-cli hub list|get SOURCE [--genome G] [--out FOLDER] [--with-genome]`: a UCSC track hub, listed or
  copied. `get` uses the network.

`SOURCE` is a sequence file or a `.dnatelier` project; a project brings its tracks with it, so `--track` is only
for tracks that are not in one.
<a id="chapter-9"></a>

# Chapter 9: The Features view

<a id="c9-s1"></a>

## 1. What a feature is

Every gene, promoter, terminator, origin, tag or note of your own is a feature. Each has:

- a **name** (the label shown on the map and in the sequence)
- a **type** (`CDS`, `promoter`, `terminator`, `rep_origin`, `misc_feature`, or any word you choose)
- a **location** in GenBank syntax, 1-based, both ends included (`2501..2560`, `complement(3655..4533)`, `join(5900..5936,1..40)` for a feature through the origin)
- a **direction** (forward →, reverse ←, or none)
- a **colour**
- free **qualifiers** (`gene=lacZ`, `note=…`)

Features move with their bases when you edit ([chapter 3](#chapter-3)). They are saved in the GenBank file. The `source` feature that spans a whole record is never drawn.

<a id="c9-s2"></a>

## 2. Make a feature

Select the bases ([chapter 3](#chapter-3)), then:

- **Feature > New Feature from Selection…** (`Ctrl+T`), or right-click the selection > **Add Feature…**. With only the cursor between two bases (nothing selected), right-click > **Add Feature Between Bases…** adds a site there (`340^341`: it covers no base, as for an insertion site).

![The New Feature dialog with 6 numbered areas](images/feature_dialog_annotated.png)

- **1 · Name.** Up to 200 characters.
- **2 · Type.** A list of the usual types; you can type another one. A new feature takes its type's usual colour and direction.
- **3 · Location.** Filled in from the selection. You can edit it:
    - `10..200`
    - `complement(10..200)` for the reverse strand
    - `join(1..50,80..120)` for a feature in several parts
    - `<10..200` or `10..>200` when it is cut at an end
- **4 · Direction.** **Forward →**, **Reverse ←** or **None (no arrow)**. Reverse wraps the location in `complement(...)`. *None* is saved as `/directional="no"`; only `misc_feature` has no arrow by default.
- **5 · Color.** A button showing the colour; click to choose another. Until you do, the feature keeps its type's colour. It is saved as `ApEinfo_fwdcolor` and `ApEinfo_revcolor` (the SnapGene / ApE way).
- **6 · Qualifiers.** One `key=value` per line (`gene=lacZ`, `note=my note`). A leading `/` is removed, quotes are removed, a line without `=` is a qualifier with no value. A key is one word of letters, digits and `_`.

The dialog stays open and says **Invalid feature** when the location cannot be read or a qualifier is badly written. The new feature is selected when you press OK.

<a id="c9-s3"></a>

## 3. Edit, hide and delete a feature

- **Edit**: double-click the feature (in the sequence, the map or the table), or select it and press `Ctrl+E`, or right-click > **Edit feature**. It opens the same dialog.
- **Right-click a feature** (in the sequence view, the map or the table):
    - **Delete feature**
    - **Hide feature** / **Show feature**
    - **Edit feature**
    - for a CDS only: **Copy Translation** and **Show Translation** ([chapter 6, section 3](#c6-s3))
- **Hidden** is a display choice: the feature stays in the file, the table (greyed) and the search, it is only not drawn. It belongs to the open file and is saved in a `.dnatelier` project.
- Features and primers stay editable while the **DNA is locked** ([chapter 3](#chapter-3)).
- **Recolor Annotations by Type** (Feature menu) gives every feature its type's standard colour. One undo step.
- Every change is in the History (`Added feature GFP`, `Deleted feature …`).

<a id="c9-s4"></a>

## 4. The Features view

A view you can place in any pane (in the default layout it is under the map). Here it fills a whole pane, so every column shows.

![The Features view in a pane of its own, with 4 numbered areas](images/features_view_annotated.png)

- **1 · Filter features…** Keeps the rows whose name, type or location contains what you type (case ignored).
- **2 · The columns.** Click a title to sort (Location by default).
    - **Name**, with a colour swatch
    - **Type**
    - **Location**
    - **Length**
    - **Strand**: → ← or —
    - **Visible**: a box that hides or shows the feature
    - Right-click a title such as Type or Strand to keep only some values (a list with counts, and **All**, **None**, **Clear filter**).
- **3 · The rows.** Click a row to select the feature everywhere (and a feature selected on the map or in the sequence highlights its row). `Ctrl`/`Shift`+click for several. `Delete` deletes the selected features, as one undo step. Double-click edits.
    - Right-click a row, on top of the feature actions above:
        - **Add to Features Database** ([section 5](#c9-s5))
        - **Show only Type = X**, **Hide Type = X**, **Show all rows**
    - Right-click several rows: **Edit…** (greyed), **Delete N Features**, **Hide All**, **Show All on Sequence**, **Show Translation (N CDS)**, **Add to Features Database**.
- **4 · Visible.** Untick a feature to stop drawing it ([section 3](#c9-s3)).

### The Display panel

The toolbar button **Filters** (or **View > Display Filter**, `Ctrl+Shift+F`) opens a panel on the right (shared place with the History: one at a time). Only the drawing changes; nothing leaves the file.

![The Display panel, with 2 numbered areas](images/features_annotated.png)

- **1 · Filters.** The toolbar button.
- **2 · The panel.**
    - **Show**:
        - **Primers**, with **From this sequence** and **From the database**, and **Show only the best binding site by default** ([chapter 10](#chapter-10))
        - **Restriction sites** (the arrow unfolds the criteria: number of sites, size, ends, Type IIS, methylation…)
        - **CDS translations**
        - **3-frame translation**
        - **Complementary strand**
        - **Transcription units**
    - **N features hidden by hand**, with **Show all**.
    - **Annotation types**: **All** and **None**, then a box per type in the file, with its count (`CDS (3)`).
- The toolbar also has quick toggles for annotations, primers, restriction sites, CDS translations and transcription units. Right-click one to open the panel.
- **View > Hide Gene Arrow when its CDS is Alone** (on by default): a `gene` feature on exactly the same bases and strand as a CDS is not drawn twice.

<a id="c9-s5"></a>

## 5. The Features Database

The parts that Detect looks for. It is a set of **sources**, one table each (a name, a type and a sequence, plus optional organism, strength, units, source). DNAtelier ships some; **your own** go in the *Local* source, which wins when two parts share a name.

- **Databases > Features Database…** opens it as a tab (it works with no file open).

![The Features Database tab, with 3 numbered areas](images/features_db_annotated.png)

- **1 · The list.** The title says how many (`77 features from 2 sources`). A **Filter features…** box, then the columns **Name**, **Type**, **Source** and **Length**. Click a title to sort.
- **2 · The sequence** of the clicked feature.
- **3 · The buttons.**
    - **Import…**: the named features of GenBank or `.dna` files.
    - **Sources**: which sources are used (here, and by Detect and the Plasmid Checkup).
    - **Help**.
- **Add yours**: right-click a feature in the table > **Add to Features Database** (single-part features; genes are skipped), or the tab's **Import…** (GenBank or `.dna` files: the named features they hold).
- Only `A C G T N` are accepted in a sequence; duplicates are skipped; the tab says why a part was rejected.
- **Remove one**: right-click it in the list for **Delete from the Features Database**. Only your own *Local*
  entries can be deleted; a published source is switched on or off as a whole, with **Sources**.
- The data is in `parts.tsv` in the data folder ([chapter 5](#chapter-5)).

<a id="c9-s6"></a>

## 6. Keeping the protein in step

Update /translation Now and Keep /translation up to Date (Feature menu): [chapter 11, section 5](#c11-s5).

<a id="c9-s7"></a>

## 7. Exporting features

**Export > Features** writes **GFF3…**, **BED…** or **NCBI Feature Table (.tbl)…**.

A feature that sits between two bases (an insertion site, `340^341`) covers no base. GFF3 writes it with start = end = 340 (the site is to the right of that base; the origin of a circle is the last base's number, never 0) and the attribute `interbase=1`, so that a reader can tell it from a one-base feature (which is also start = end); DNAtelier reads that attribute back. BED writes a zero-length interval (340 340). The NCBI feature table has no form for such a site that could be confirmed, so it is left out and the status bar says how many.

<a id="c9-s8"></a>

## 8. From the command line

- `DNAtelier-cli inspect FILE.gb`: length, circular, and every feature (`index`, `kind`, `label`, `start`, `end`
  1-based, `strand`, `location`; a CDS also carries its `protein`; a site between two bases such as `340^341` has
  `start` = `end` = 340 and `between_bases` true). **Run it before acting on a plasmid.** On a file of several records it
  answers each record in turn (`records`: `name`, `length`, `circular`, `features`, `placed`, `order`; a FASTA record's bases are not read, and past 30
  records of a GenBank file only the first 30 carry features): `inspect genome.fa#chr2` gives one in full.
- `DNAtelier-cli feature FILE.gb NAME`: one feature (a label, case ignored, or `#INDEX`), its bases in its own
  direction and the protein of a CDS.
- `DNAtelier-cli export FILE gff3|bed|tbl OUT`: the features alone, in the format a submission or a browser wants.

There is no command that adds a feature by hand; `annotate --add` adds the ones it finds
([Detect Features and Plasmid Checkup](#chapter-18)).
<a id="chapter-10"></a>

# Chapter 10: The Primers view

<a id="c10-s1"></a>

## 1. Primers in DNAtelier

- A **primer** is a short DNA oligo (8 to 200 bases, `A C G T` and IUPAC codes, 5′→3′). A lower-case 5′ part is a **tail** (a restriction site, a homology arm): it does not have to match.
- Where a primer **binds** is never stored; it is found again after every edit. A primer binds where its 3′ end matches ([section 4](#c10-s4) gives the rule), on either strand, across the origin of a circular sequence.
- Primers live in three places:
    - the **Primer Database** (a table kept in your data folder, shared by every file)
    - **this file's own primers** (`primer_bind` features that came with the GenBank file; shown "From this sequence")
    - **temporary** primers (designed, or made by an assembly, not saved yet; drawn in a different colour)
- A primer in the database is drawn on a sequence when it binds there. **Import to This Sequence** makes it part of the file; Save writes it.

<a id="c10-s2"></a>

## 2. Make a primer

Select the bases you want to prime from, then:

- **Primers > New Primer (Forward) from Selection** (`Ctrl+R`): the primer is the selection as it reads.
- **Primers > New Primer (Reverse) from Selection** (`Ctrl+Shift+R`): the reverse complement of the selection.
- **Primers > New Primer…** (`Ctrl+Shift+P`): the same dialog, to type one.
- Or right-click the selection > **Add Primer (F)** / **Add Primer (R)**.

![The New Primer dialog with 4 numbered areas](images/primer_dialog_annotated.png)

- **1 · Name.** Required, at most 60 characters. The first free `primer1`, `primer2`… is suggested, already selected: type to replace it. A name already used for *another* sequence is refused.
- **2 · Sequence.** 8 to 200 bases. A selection longer than 200 leaves the box empty.
- **3 · Reverse complement.** Replaces the text by its reverse complement.
- **4 · Note.** One line, up to 200 characters.

Under the boxes, the dialog checks the primer as you type (250 ms after you stop). Each line has a mark: ✓ fine, **?** a warning, ✗ a problem.

- **Length** and **Tm** of the whole primer. The Tm is the SantaLucia 1998 nearest-neighbour value (as in Primer3 and Biopython), with Mg²⁺ counted as sodium. It uses the PCR conditions of Tools > Settings > Primers ([chapter 5, section 3](#c5-s3)).
- **The checks** (the limits are in Settings and can be changed):

| Check | ✓ | ? | ✗ |
|---|---|---|---|
| Tm | 52 to 65 °C | within 7 °C outside | further |
| GC | 40 to 60 % | within 10 % outside | further |
| 3′ clamp | 1 to 3 G/C in the last 5 bases | otherwise | never |
| Hairpin ΔG | | below −2 at the 3′ end, or −3 anywhere | below −6 |
| Self-dimer ΔG | | 3′ end below −5, or −9 anywhere | 3′ end below −8, or −12 anywhere |

    - The hairpin and dimer values are a quick check at 37 °C on perfect pairing, not a full fold.
    - A primer with IUPAC codes shows its Tm as a range, judged on the lowest value; its hairpin and dimer checks are not calculated.
- **Binds here**: where it binds in this sequence (`2,001–2,022 → exact`, `3,351–3,369 ← 2 mismatches`), or ? if nowhere.
- **Non-specific (sequence)**: ✗ if the whole annealing part binds more than once; ? if its 3′ end (last 12 bases, exact) also matches elsewhere.
- **Non-specific (genome)**: the same against a background genome ([section 6](#c10-s6)). It says `no genome set (Primers → Options)` until you choose one.

**Save** puts the primer in the database. Edit one later from the database tab ([section 5](#c10-s5)) or by right-click.

<a id="c10-s3"></a>

## 3. The Primers view

The primers that bind the open sequence, as a view you can place in any pane. Here it fills a whole pane, so every column shows. The line above the list says how many (`7 primers on this sequence`).

![The Primers view in a pane of its own, with 4 numbered areas](images/primers_view_annotated.png)

- **1 · The columns.**
    - **👁**: the box that draws or hides the primer on the sequence
    - **Name**
    - **Sequence (5′→3′)**: a lower-case start is the tail; a long sequence is cut at 24 bases (drag the column wider to read more)
    - **Length**
    - **Tm °C**: of the bases that anneal at that site, the tail left out
    - **Match**: how it matches here, for example `Sequence, exact`
    - **Structure**: ✓, or the worst hairpin / self-dimer (`? self-dimer −11.3`)
- **2 · A primer.** One row per primer; it opens (▸) to show **one row per binding site** when it has several, the best first (Settings > Primers can list them along the sequence instead, [section 4](#c10-s4)). Click a row to select the primer on the sequence (a primer with several sites: its best one, fewest mismatches near the 3′ end first); double-click to edit it.
- **3 · The eye column.** Untick a primer, or only one of its sites, to stop drawing it. This is the same as right-click > **Hide in This File**.
- **4 · The buttons.**
    - **New…**: the New Primer dialog ([section 2](#c10-s2))
    - **Edit…**
    - **Database…**: opens the Primer Database ([section 5](#c10-s5))
    - **Options…**: Settings > Primers ([section 4](#c10-s4))
- Right-click a primer for **Edit…**, **Delete from Primer Database**, **Import to This Sequence**, **Hide in This File**, **Hide This Site**, **Show All Sites** (the same menu as on the sequence). A title such as Match or Structure can be right-clicked to keep only some values.
- Select several primers first and the menu acts on all of them: **Delete N from Primer Database**, **Import N to This Sequence**, **Hide All in This File** and **Show All in This File**.

<a id="c10-s4"></a>

## 4. When a primer is said to bind

![How a primer is judged: the oligo itself, where it binds, then one score](diagrams/d3-primer.svg)

Tools > Settings > Primers (also **Primers > Options…**), "Primer binding". The numbers and their limits are in [chapter 5, section 3](#c5-s3). What they mean:

- **3′ bases compared**: only these 3′-most bases are compared; the match then extends toward the 5′ end.
- **Of which exact at the 3′ end**: the polymerase starts at the 3′ end, so these bases never tolerate a mismatch.
- **Mismatches allowed**: in the compared bases, never in the exact 3′ ones. 0 finds exact sites only.
- **Minimum Tm of a site**: a site counts only if the bases that anneal there melt at this temperature or above. Mismatches count in the Tm.
- **Show only the best binding site by default**: a site is ranked by fewest mismatches in the last 5 bases, then fewest mismatches, then longest.
- **Primers list: a primer's sites along the sequence**: off, the sites under a primer in the Primers list are listed best first (the same ranking); on, in their order along the sequence.
- A primer shorter than 8 bases has no sites. At most 50 sites per primer and sequence are drawn.
- The mis-priming check ("3′ check"): how many 3′ bases are compared elsewhere, and how many mismatches are allowed (the *Non-specific* lines of [section 2](#c10-s2)).

Display: the **Display panel** ([chapter 9](#chapter-9)) has **Primers**, **From this sequence**, **From the database**. The right-click menu is in [section 3](#c10-s3).

<a id="c10-s5"></a>

## 5. The Primer Database

**Databases > Primer Database…** (`Ctrl+Shift+D`), or **Primers > Primer Database…**: a tab of the window that works with no file open.

![The Primer Database tab with 3 numbered areas](images/primer_db_annotated.png)

- **1 · The list.** One row per primer. Columns:
    - **In file**: ticked when the primer is part of the open file
    - **Name**, **Sequence (5′→3′)** (lower case is the tail), **Length**, **Tm °C**
    - **Match**: how many sites it has in the file open in this window
    - **Structure**: ✓ or the worst hairpin / dimer
    - **Added** (date), **Note**
    - Right-click: **Import to <file>**, **Edit…**, **Delete from Primer Database**.
- **2 · The sequence** of the clicked primer, and (with ▸) its sites in the background genome.
- **3 · The buttons.**
    - **New…**, **Edit…**, **Delete** (asks first)
    - **Import…**: `.tsv`, `.csv`, `.txt`, `.fa`, `.fasta`. A table needs a name then a sequence, separated by tab, comma or semicolon; other columns, a header line, blank lines and `#` lines are ignored. It reports `Imported N primers: A new, B already in the database` and lists those skipped (a name used for another sequence) and the lines it could not read. One undo step. The same as **File > Import > Primers**.
    - **Export…**: FASTA (`.fa`), CSV (`.csv`) or TSV, with the columns name, sequence, note, added. The same as **File > Export > Primers > Primer Database…**.
    - **Export for Ordering…** ([section 2](#c12-s2))
    - **Options…** ([section 4](#c10-s4)) and **Help** (how to use it; where it is kept, its size, count, duplicates).

The table is the file `primers.tsv` in the data folder (tab-separated: `name`, `sequence`, `note`, `added`). Names are unique. It is read when the program starts, so edit it outside DNAtelier only while DNAtelier is closed. When you open a GenBank file, its own primers are added to the database (`7 primers from this file added to the primer database` in the status bar).

<a id="c10-s6"></a>

## 6. Is the primer specific? The background genome

A primer that works on a plasmid may bind a genome elsewhere. Choose a genome in **Primers > Options…** (**Genome file**: a FASTA or GenBank file, possibly with several chromosomes) or with the toolbar's **Background genome** box, and tick **Also check a genome**. Then the **Non-specific (genome)** check:

- ✗ the whole primer binds somewhere in the genome
- ? only its 3′ end (last 12 bases, exact) does
- ✓ neither

A progress window (**Background Genome**, with Cancel) shows while it runs. If it could not search every sequence it says `Only N of M sequences were searched … not conclusive`. If the open file is itself the genome it says so. A genome can also be fetched from NCBI: Import > DNA > Background Genome from NCBI….

<a id="c10-s7"></a>

## 7. Limits worth knowing

- Primers are 8 to 200 bases. Design needs a product at least as long as a primer.
- The checks are quick estimates, not a thermodynamic simulation; use them to rank and to catch problems, and let the order house's own tool have the last word.

<a id="c10-s8"></a>

## 8. From the command line

- `DNAtelier-cli order PRIMERS.csv NEW_FILE [--format idt|plain] [--scale 25nm] [--purification STD]`: the columns
  are exactly `id,sequence`. Every primer is checked first, one problem writes nothing, and the output file must
  not exist.
- Designing primers, rather than listing them, is `DNAtelier-cli pcr` ([the PCR chapter](#chapter-21)) and
  `DNAtelier-cli kld` ([assembly](#chapter-13)).

The Primer Database itself has no command: it is the window's own store.
<a id="chapter-11"></a>

# Chapter 11: The Protein view

<a id="c11-s1"></a>

## 1. What this chapter covers

- **How DNA is read as protein**: the translation drawn on the sequence, and the **genetic code** that decides it.
- **The Protein view**: one protein, its letters, its mass and charge, and tracks under it.
- **Detect ORFs**: finding the open reading frames of a sequence, annotated or not.
- **Codon tools**: codon usage tables, **Recode** a gene for a host, and **Recode** it into another genetic code (the same window).
- DNAtelier has **no** codon "harmonisation", host database or back-translation. It ships **no** codon usage table either (the published ones carry no licence): you import or make your own.

<a id="c11-s2"></a>

## 2. The Protein view

Open it with the pane view picker (**Protein**, Views column). **Click a CDS** in any view, or **select a stretch of DNA** (1 to 300,000 bases), and its protein appears. The picker shows a **WIP** badge on this view.

![The Protein view of the Ampicilin CDS, with 5 numbered areas](images/protein_view_annotated.png)

- **1 · The title.** `Ampicilin · CDS 521–1,381, forward strand · 286 aa + stop`; ` · Table N` only when not table 1. For a selection: `Translation of S–E in frame +1`.
- **2 · 3D structure… and Frame.**
    - **3D structure…** looks up or predicts a structure ([section 3](#c11-s3)). It is greyed with no amino acid before the first stop.
    - **Frame**: `+1 +2 +3 −1 −2 −3`, only for a DNA selection (a CDS has its own frame).
- **3 · The letters.** Blocks of 10, rows as wide as the pane; the number of each row's first residue at the left, the end of each block numbered above. `*` is a stop.
    - **Select letters** with the mouse: their codons are selected in the sequence, and every view scrolls there. What you select in the sequence is marked here (a blue bar and `[ ]`).
    - A selection inside the shown CDS keeps it shown; selecting another CDS switches to it.
- **4 · The track legend.** One check box per track; each ticked track is drawn as a row under every line of letters (the picture shows three). Your choice is remembered. Hover a cell for its value.
    - **Selection**: always on.
    - **Structure** (helix, strand, loop) and **Confidence** (pLDDT): need a 3D model; greyed until you get one.
    - **Hydrophobicity** (Kyte-Doolittle: red up is hydrophobic, blue down hydrophilic). On by default.
    - **Size**: side-chain volume.
    - **Charge**: `+` for K, R (pale for H), `−` for D, E. On by default.
    - **Property**: colours by group (aliphatic, aromatic, positive, negative, polar, `P`/`G`, cysteine).
- **5 · The properties line**, **below** the letters: `286 aa · 31.52 kDa · pI 5.92 · charge −4.4 at pH 7`.
    - Computed up to the first stop. A stop inside the CDS is reported (`stop codon at aa N`); an `X` is left out of the mass.
    - Mass: average residue masses plus water. pI and charge: Henderson-Hasselbalch with the EMBOSS pKa values.
- When the CDS contains features, a small list of them sits under the letters: click one to select it.
- There is **no right-click menu** here, and no one- or three-letter switch (one letter only). Selecting letters is a plain mouse selection.
- A wide pane puts the 3D view beside the letters; a tall one puts it below.

<a id="c11-s3"></a>

## 3. 3D structure

**3D structure…** (a button of the Protein view) opens a window that finds a structure for the protein. Pick the source, then press **Get structure**. The window **says which service the sequence goes to before it asks**, and nothing is sent until you press the button. The sequence leaves your computer only for the PDB, ESMFold and *Auto* sources.

- **Sources**
    - **Auto**: your cache first, then AlphaFold DB (when the CDS has a UniProt accession in its `db_xref`, or you type one), then the PDB, then ESMFold. It takes the closest PDB entry of 90 % identity or more by itself.
    - **PDB**: **Search PDB** lists the entries that have a chain like your protein (50 % identity or more, over 25 amino acids or more), the closest first, with identity, how much of the protein the chain covers, title, organism, method, resolution and chains. Pick one and press **Show this entry** (or double-click it); it is then the one kept for this protein.
    - **Linked entries**: **List entries** lists the PDB entries the CDS links in its `db_xref` (`PDB:1BTL`, as ENA records have them) and those the PDB maps to its UniProt accession. Each is compared with your protein on its closest chain, so a link to another protein shows a low identity. Only the codes and the accession are sent. It is chosen to begin with when the CDS has PDB links (NCBI records carry no PDB links, but often a UniProt accession).
    - **AlphaFold DB**: by UniProt accession (only the accession is sent).
    - **ESMFold**: a prediction from the sequence alone, up to 400 amino acids, on Meta's ESM Atlas server.
    - **Local command**: your own AlphaFold / ColabFold / Boltz, as a command with `{fasta}` and `{pdb}` in it.
- **The cache.** Structures are kept in the `structures` folder of the data folder ([chapter 5](#chapter-5)): the same sequence is not asked for twice. Delete the folder to forget them.
- **The model.** It shows in the Protein view beside the letters (under them in a tall pane), for as long as that protein is shown: a tube through the backbone, thick in helices, medium in strands, coloured by confidence, rainbow, chain or secondary structure. The residues you select in the sequence are highlighted on it, with their atoms. On a PDB entry the chains are aligned to your protein, so their own numbering and missing residues do not matter; the line above the model says when only part of the protein is in it. Above the model, what the database says about the structure: name, source, entry (a link), method, resolution, organism, identity, coverage, chains, mean pLDDT and how much of the protein is in the model.
- **Mouse.** **Click** a residue to select its codons (`Shift`+click selects up to it); **drag** to turn; **right-drag** to move; **wheel** to zoom; **double-click** to fit; **hover** for a residue's name.
- **Open 3D view in the browser** shows a self-contained page (3Dmol.js): cartoon, sticks or surface, coloured by confidence (pLDDT, as AlphaFold DB does), rainbow or chain. **Save PDB…** keeps the file.
- A prediction is a model, not a measurement: the low-confidence (orange) parts are not reliable.
- **Import > Proteins > Protein FASTA (3D Structure)…** and **From NCBI (Protein)…** open this window on a protein with no DNA.

<a id="c11-s4"></a>

## 4. The genetic code

- **Where**: the second toolbar row, **Genetic code:** and a button such as **Code 1**. Click it for the list (`N – Name`, one checked), then your own codes, then **Manage codon tables…**.
- **It is a setting, not part of the file.** It is kept in **Tools > Settings > General > Genetic code**, with **Allow alternative start codons** (off) and **Show the genetic code in the toolbar** (on); the code is `1 – Standard` by default, and every file opens with it (a new sequence too): the setting is global, so opening a second file puts the toolbar back on Code 1 for the first as well. A `.dnatelier` project opens with the code it was saved with. A file carries only `/transl_table` for each CDS, which wins for that CDS. A `.dnatelier` project carries the code in use.
- **Codes**: every NCBI table (the toolbar, Settings, Recode CDS and the editor all list the same codes), plus:
    - **101 Syn61** and **102 Syn57**: recoded *E. coli* (some codons removed, shown as `X`)
    - **your own codes**: numbers 110–254 (145 at most)
- **Codon tables…** (a window): a chart of the 64 codons, 16 rows by 4 columns.
    - Each cell: the codon, its amino acid (or `X` for unused, `*` for stop), a **can start a protein** check box, and its **per thousand** usage.
    - **Genetic code** row: list, name, **Save**, **Duplicate**, **Delete**. Changing a built-in code makes a copy `… (edited)`: NCBI and recoded codes never change.
    - **Codon usage** row: list, source note, **New** (all codons equal), **Duplicate**, **Import…**, **Export…**, **Delete**, **Use** (score genes against it).
- **Codon usage tables are CSV**: `# name:`, `# source:` comment lines, then `codon,aa,per_thousand[,start]`. Exactly 64 codons; RNA `U` is read as `T`. A plain `codon,frequency` list also works. `demo/codon_usage_ecoli.csv` is an *approximate* *E. coli* K-12 table for trying things.
- The table in use is also used by **Plasmid Checkup** (a codon adaptation index, and the number of rare codons: used less than a tenth as often as the best synonym).

<a id="c11-s5"></a>

## 5. Keeping `/translation` in step

- **Feature > Keep /translation up to Date** (on by default): when you save a GenBank file, the `/translation` of every CDS that has one is recomputed from its own bases, `/codon_start` and `/transl_table`. Autosave never does this.
- **Feature > Update /translation Now**: the selected CDS, or all when none is selected. One undo step: `Updated /translation of N CDS(s) … (Ctrl+Z undoes it).`
- Saving counts this as its own undo step: `Ctrl+Z` after a save undoes the refresh, and the file then counts as modified.
- **Export > Protein**:
    - **CDS Translations (FASTA)…**: one record per CDS, final stop removed, with its own table.
    - **Translation of the Selection (FASTA)…**: for 3 or more selected bases, always **frame +1** of the selection.

<a id="c11-s6"></a>

## 6. From the command line

- `DNAtelier-cli export FILE proteins OUT`: every CDS translation as FASTA.
- `DNAtelier-cli inspect` and `feature`: each CDS carries `protein` (`frame`, `table`, `length` without the stop,
  `sequence` with `*` for a stop), or a `note` saying why not. It is what Copy Translation gives in the window
  (`/transl_except` and a start codon read as Met included). A `warning` beside it means DNAtelier could not
  follow that CDS's annotation in full and read it plainly from `/codon_start` and the table.

The 3D structure viewer has no command.
<a id="part-3"></a>

# Part 3 — The tools

<a id="chapter-12"></a>

# Chapter 12: Design primers, and PCR

<a id="c12-s1"></a>

## 1. Design primers for a region

Select the region to copy, then right-click > **Design Primers for This Sequence…**. It opens a **PCR** tab and designs at once. (A PCR tab can also be added with **＋** next to the view tabs.)

![The PCR tab after designing primers for 1,501 to 1,900, with 6 numbered areas](images/pcr_annotated.png)

- **1 · Template.** Your sequence, editable. Select a region on it to design for it (the *Region* line says which). Editing the template clears the designed pairs.
- **2 · Primers.** The forward and reverse primer in use, written `name  (start, N mismatches)`. The lists hold this file's own primers, primers you clicked on the template (`Shift`+click a primer on the other strand), and the pairs designed here (`· designed`). By default the file's own pair that gives the shortest product is picked; a designed pair is never picked for you.
- **3 · Design settings.**
    - **Tm** (target; default 60 °C, 45 to 75)
    - **Length**: from 18 to 25 bases (the limits are 12 to 40)
    - **Search window**: 0 bp by default (0 to 2000). The forward primer may start up to that many bases before the region and the reverse primer end that many after it. With 0, the product is **exactly** the region.
    - **Design** runs the search. The pairs are listed best first.
- **4 · The pairs.** The best 5. Columns: **Forward 5′→3′**, **Reverse 5′→3′**, **Tm F / R °C**, **Product bp**, **Penalty**, **Notes** (starting with the pair's worst mark). Click one to use it.
- **5 · The checks of the chosen pair.** The checks of [section 2](#c10-s2) for each primer, plus **Heterodimer (F × R)**. Rows can be opened for the details.
- **6 · Open Product / Save Pair to Primer Database…** Open Product opens the PCR product as a new unsaved sequence (named `<file>_<F>_<R>`). Save Pair asks a name (at most 58 characters) and saves `<name>_F` and `<name>_R`. A designed pair is temporary until you save it.

How a pair is chosen:

- Every start and length in the allowed range is a candidate. With a window above 0, a candidate more than 5 °C from the target Tm is dropped; with window 0 it is not, and the best pair is taken whatever its Tm.
- Each primer gets a **penalty** (lower is better):
    - 1 per °C from the target Tm
    - 1 per 5 % of GC beyond 40 to 60 %
    - +1 if the last base is not G or C
    - +1 if more than 3 of the last 5 bases are G or C
    - +2 for a run of 5 or more identical bases
    - 1 per kcal/mol of hairpin and self-dimer beyond the limits above
    - +5 for each other place where its 3′ end (12 bases) also binds in the sequence
- The best 25 on each side are paired. A pair's penalty is both primers' penalties, plus the Tm difference, plus 1 per kcal/mol of 3′ cross-dimer beyond −5. Pairs whose product is shorter than the longer primer are dropped.
- On a circular template, primers and region may pass through the origin.
- If nothing fits, it says `No pair found: widen the search window, the length range or the Tm.` A region of about 25 bases or fewer gives no pair.

**What the product is.** The forward primer's tail, the template between the two primers, and the reverse complement of the reverse primer's tail. A primer with mismatches **overwrites** the template there, so the product carries those mismatches. The product is shown in the right column (read only), with `N bp (template a–b + T bp of tails)`. If the reverse primer is not downstream: `No product: the reverse primer is not downstream.` The tab predicts the product only; it does not simulate annealing beyond the checks.

<a id="c12-s2"></a>

## 2. Order primers

- **File > Export > Primers > For Ordering (IDT plate, CSV)…**, or **Export for Ordering…** in the database tab. It uses the primers selected in the tab, else all of them. An empty database says so.
- The dialog **Export primers for ordering** asks:
    - **Format**: *IDT plate (CSV)* or *Name and sequence (CSV)*
    - **Scale**: 25nm (default), 100nm, 250nm, 1um, 2um, 5um, 10um
    - **Purification**: STD (default), PAGE, HPLC, IEHPLC, RNASE, PAGE_HPLC
- The plate file has the columns `Well Position,Name,Sequence,Scale,Purification`. Wells fill down the columns of a 96-well plate (A1 to H1, then A2…). More than 96 primers make one file per plate (`name_plate1.csv`, …).
- The plain file has two columns, no header. Sequences are upper-cased; IUPAC codes are kept.

<a id="c12-s3"></a>

## 3. From the command line

- `DNAtelier-cli pcr check|run PLASMID TARGETS.csv [--out DIR] [--tm 60] [--min-len 18] [--max-len 25]
  [--window 0] [--full]`
    - `TARGETS.csv` has the columns `id,target`. A target is a feature name, `#INDEX`, or `START..END` (1-based,
      inclusive; START > END goes through the origin of a circular plasmid).
    - Up to 5 pairs per row with their checks, product size, penalty and `mark`. `run` also writes
      `primers.csv`, `report.jsonl` and `settings.json` in a new folder.
    - Do not widen `--window` without the user's agreement. A value beyond the window's limits is used with a
      warning, for that run only.
- `DNAtelier-cli order` turns the chosen primers into a supplier's file ([the Primers view](#chapter-11)).
<a id="chapter-13"></a>

# Chapter 13: Assembly

<a id="c13-s1"></a>

## 1. What is here

- **Assembly**: join pieces of DNA into one new sequence, and design the primers or oligos that make the joins work. Methods: **Gibson / HiFi**, **Golden Gate**, **Restriction / ligation**, **KLD**, and (a tab of its own) **Recombineering**.
- **Restriction sites and digests**: where enzymes cut, and a virtual gel of the pieces.
- **Test Synthesis**: will a company be able to make this fragment?

Assembly never changes the files you build from. The product opens in a **new unsaved window**.

<a id="c13-s2"></a>

## 2. The Assembly tab

**Tools > Assembly** lists the methods; **Tools > Recombineering** is separate. Both open as a **tab** of the window (the same tab is shown again when you reopen it) and need no open file. A pane's view picker (Tools) offers them too. They have no keyboard shortcut.

![The Assembly tab with a Gibson design of 2 fragments, with 5 numbered areas](images/assembly_annotated.png)

- **1 · The top strip.**
    - **Method**: *Gibson / HiFi*, *Golden Gate*, *Restriction / ligation*, *KLD*. A **WIP** badge marks methods still being finished: Golden Gate and Recombineering.
    - **Fragments**: how many pieces (1 to 12; starts at 3). Reducing it asks before dropping a piece that already has a source.
    - Settings of the method ([section 3](#c13-s3)): **Overlap**, **Overlap Tm ≥**, **Annealing Tm**, **Enzyme**.
    - **Circular product (plasmid)**: on by default.
    - **Full report…**: every junction, check and oligo in detail (tabs *Junctions*, *Checks*, *Oligos*).
- **2 · The fragment map.** One box per fragment, left to right, in the order they are joined.
    - An empty box is dashed grey: *Fragment 2, click to choose a source*.
    - A filled box is a coloured arrow `2 · name` with a mini map of its features, its length, `+tails` if primers add something, `◂` if it is reverse-complemented, `[vector]` for a vector.
    - Between two boxes, a **junction pill** shows what joins them, then its Tm and GC, with ✓ (fine), **?** (warning) or ✗ (problem). Click it for the details.
    - For a circular product, an arrow says `junction 2 → 1 closes the circle`.
- **3 · The product tile.** A ring (circular) or bar (linear) in the fragments' colours, with a dot per junction. It says `Product, when every junction fits` until it does, then `5,936 bp circular`. Click it to see the exact product below.
- **4 · The status and the buttons.** A line such as `✓ Every junction checks out: 5,936 bp circular product, 4 oligos. Perform assembly is ready.`, then:
    - **Design primers**: adds what the method needs to the ends ([section 3](#c13-s3)). It replaces any primers chosen before.
    - **Save fragments…**: writes each fragment as a `.gb` file in a folder you choose (PCR products with their tails; a vector as `<name>_backbone`). Asks before replacing files.
    - **Save primers to database**: adds the design's primers to the Primer Database ([chapter 10](#chapter-10)) and says how many were new, already there, or refused because the name is taken by another sequence.
    - **Perform assembly**: opens the product in a new unsaved window named *Assembly product*, with the features moved into place and the primers that made the fragments drawn. Enabled only when every junction fits and no check is red.
- **5 · The source of the selected fragment** (bottom), and its controls (right).

### Choose the pieces

- **Click a grey box** (or its ▾): **Currently open files**, **Recently opened files** or **Browse…**. A source is a *copy*: editing the file afterwards does not change the fragment.
- A source up to **200,000 bp** is used whole at once. A longer one asks you to select the stretch to use, then press **Use as fragment**.
- **Use part of a file**:
    - **Selected stretch**: select bases in the view (or click a feature), then **Use as fragment**.
    - **PCR with two primers**: choose a **Forward primer** and a **Reverse primer** of the file (they must bind exactly); the fragment is their PCR product.
- **Reorder**: drag a box. Double-click a box (or right-click > **Reverse complement**) to flip it.
- **Right-click a fragment**: **Source**, **Move left**, **Move right**, **Reverse complement**, **Destination vector (cut at its two sites)** (Golden Gate) or **Vector (cut at its one or two sites)** (Restriction / ligation), **Clear this fragment**.

<a id="c13-s3"></a>

## 3. The methods

![An assembly from the pieces to the product](diagrams/d4-assembly.svg)

The panel checks the fragments **as they are**. **Design primers** then adds what is missing, and the checks run again.

### Gibson / HiFi

- Neighbours fit when the end of one equals the start of the next over **at least 15 bp**.
- Settings: **Overlap** 20 to 40 bp (limits 15 to 60 and 15 to 80), **Overlap Tm ≥** 52 °C (40 to 75), **Annealing Tm** 60 °C (45 to 72).
- **Design primers** gives each junction the shortest overlap that reaches the overlap Tm, shared half on each primer as a 5′ tail (lower case). An overlap that already exists needs no tail. Primers are named `<fragment>-F` and `<fragment>-R`; the annealing part is 18 to 35 bases reaching the annealing Tm.
- Checks per junction: **ends fit**, **length** (shorter than the minimum overlap: lower efficiency), **Tm**, **GC** (35 to 65 %), **unique** (red if the overlap occurs more than once, so wrong joins are possible), **hairpin**, **distinct** (warning if two overlaps share a 10-base stretch). Also: the product, that the circle closes, and fragment length (a fragment under 200 bp is flagged short).
- Linear or circular product.

### Golden Gate (WIP)

- **Enzyme**: *BsaI*, *BsmBI / Esp3I*, *BbsI* or *SapI* (SapI leaves 3-base overhangs, the others 4).
- Each fragment is cut at its sites; a junction fits when the right overhang of one equals the left overhang of the next. A **destination vector** is cut at exactly two sites facing away from each other.
- **Design primers** adds a tail to each primer: a `ttt` pad, the enzyme site, a spacer and the overhang. Overhangs are chosen from a validated set of 25 four-base overhangs (Potapov 2018), avoiding palindromes, weak GC / AT, and overhangs equal or one base apart.
- Checks: **enzyme sites in a fragment** (red: *domesticate*, mutate them), sites left in the product, and per junction **unique**, **not palindromic**, **orthogonal**, **GC mix**, **validated**.

**Try it** with the made-up files `demo/demo_vector.gb`, `demo_insert.gb` and `demo_terminator.gb` (made by `scripts/make_demo_files.py`; the vector has two BsaI sites facing away from the backbone). Set **Method** to *Golden Gate* and **Enzyme** to *BsaI*, choose the three files as fragments 1 to 3, right-click Fragment 1 and tick **Destination vector**, then press **Design Primers**. Expect `✓ 2,620 bp circular` and 4 oligos (the vector is cut, not amplified). Each junction card shows the two ends with the site and cut marked. To see the checks go red, reverse-complement the insert (its sites now face the wrong way) or choose *BsmBI* (the vector has no BsmBI sites, and the panel says so).

### Restriction / ligation

- Extra controls: **Left end site** (default EcoRI), **Right end site** (default BamHI), and a list **Fragments cut by these sites (click one to use it)**: the digest of the source, each row `✓ a–b · N bp · end / end`, coloured when its ends do not fit the neighbours.
- A **vector** (a whole circular file is marked automatically) is cut at one or two sites; the longer arc is kept.
- Ends fit when they are the same kind (5′, 3′ or blunt) with the same overhang bases, whatever the enzyme.
- Checks: **ends fit**, **sites** (restored, destroyed, hybrid), **sites inside a fragment** (red), **vector self-ligation** (warning: dephosphorylate with CIP or rSAP), **orientation** (warning: a piece can go either way, so 2ⁿ products).
- There is nothing to design: *uses the sites the fragments already have*.

### KLD (mutate a plasmid by PCR)

KLD (kinase, ligase, DpnI) changes a circular plasmid by PCR around it, so you edit the plasmid and the tool designs the primers.

![The KLD page with 5 numbered areas](images/kld_annotated.png)

- **1 · Current sequence (editable).** The open file. **Your edits are the changes**: KLD compares it with the sequence as last saved. (Edit it normally; `Ctrl+Z` works.)
- **2 · Changes KLD can make.** A ticked list: *Mutation*, *Insertion*, *Deletion*, *Replacement* (`Insertion at 1,006: +8 bp ATCGATCG`). Untick one to leave it out.
- **3 · The primers.** `KLD-F` and `KLD-R` with their length and Tm. New bases are lower case. The forward primer starts at the change and runs right; the reverse starts just left and runs left. Up to 40 new bases ride on `KLD-F` alone; more are split between both.
- **4 · After KLD (read only).** The edited plasmid with the primers drawn.
- **5 · The settings.** **Annealing Tm** 60 °C (45 to 72), **Group changes within** 30 bp (1 to 500), **Warn for insertions above** 120 bp (1 to 500), **Copy primers**, **Save as new file…** (`<name>_KLD.gb`).
- Needs a **circular** sequence of **100 bp or more**; at most 500 new bases; it says so when there is no saved sequence to compare with.
- From a list of HGVS mutations (`lacZ:D120A`) use `DNAtelier-cli kld` ([section 5](#c13-s5)).

### Recombineering (WIP)

**Tools > Recombineering**: replace a region of a circular genome by a cassette (λ Red).

- Two fixed boxes, **Genome** and **Cassette**. Choose the genome, **select the region to replace** (nothing selected inserts at the cursor), press **Use**; then choose the cassette.
- **Left homology** and **Right homology**: 50 bp by default (35 to 50,000). **Annealing Tm** 60 °C.
- **Design primers** gives the cassette primers `Rec a-b-F` / `-R`, whose 5′ tails are the genome's homologies. **Perform Edition** saves them to the database and opens the edited genome (region replaced, origin and features kept).
- Homology is checked only against the genome itself.

<a id="c13-s4"></a>

## 4. Good to know

- **Circular**: Gibson, Golden Gate and Restriction / ligation work linear or circular; Recombineering and KLD need a circular sequence.
- Assembly works on **copies**: it never changes a source file, and there is no undo for it (nothing was changed). KLD is different: it works on the open file's real edits.
- **Design primers** replaces primers you chose before. A vector is cut, not amplified.
- The product preview only appears when every junction fits.
- The Assembly settings are not saved between sessions; they start from their defaults.

<a id="c13-s5"></a>

## 5. From the command line

Gibson, KLD and recombineering are on the command line. **Golden Gate and Restriction / ligation are not**:
they exist only in the window.

- `DNAtelier-cli gibson check|run FRAGMENTS.csv [--out DIR] [--name assembly] [--linear] [--min-overlap 20]
  [--max-overlap 40] [--overlap-tm 52] [--tm 60]`
    - The columns are `id,source` plus optional `region` and `orientation`. `source` is a GenBank or FASTA file
      (relative to the table); `region` is `START..END` (1-based; START > END through the origin of a circular
      file), a feature name or `#INDEX`, empty for the whole file; `orientation` is `forward` (default) or
      `reverse`. At least 2 rows; one bad row stops everything.
    - It designs the primers and checks the junctions as the panel does. JSON: `settings`, `warnings`,
      `verdict` (ok / warn / bad), `fragments`, `junctions`, `checks`, `primers`, `product`. `run` also writes
      `<name>.gb`, `primers.csv` and `report.json` in a new folder. The exit code is 1 for an error, **not** for
      a `bad` verdict: read `verdict`.
- `DNAtelier-cli kld check|run PLASMID.gb MUTATIONS.csv [--out] [--tm 60] [--group 30] [--warn 120]`: columns
  `id,mutation` in HGVS (`lacZ:p.Asp120Ala`, `lacZ:c.360G>C`, `o.1234_1240del`). Writes `<id>.gb` (with both
  primers), `primers.csv`, `report.jsonl` and `settings.json`.
- `DNAtelier-cli recombineering check|run GENOME.gb TABLE.csv [--out] [--homology 50] [--tm 60]
  [--primers-only]`: columns `id,region,cassette` (+ `orientation`); a cassette of `none` is a deletion with no
  primers. Replacements and deletions only, not an insertion between two bases. Each recombinant is a full copy
  of the genome, megabytes per row for a bacterial genome, so use `--primers-only` when only the primers are
  wanted.
<a id="chapter-14"></a>

# Chapter 14: Restriction sites and digests

<a id="c14-s1"></a>

## 1. Restriction sites

- DNAtelier knows **252 common enzymes**: 54 are Type IIS (`BsaI`, `BsmBI`, `BbsI`, `SapI`…), 45 blunt, 161 have aliases (isoschizomers: `AarI` is also `PaqCI`). Sites of 4 to 15 bases, with degenerate (`GGYRCC`) and interrupted (`CCANNNNNTGG`) sites. Both strands are searched, across the origin of a circular sequence.
- Only four enzymes cut *only* methylated DNA (`BisI`, `BlsI`, `DpnI`, `GlaI`) and are hidden by default. Blocking by Dam, Dcm or CpG methylation is **not** modelled.
- **Owned** marks the enzymes in your own inventory (a list kept in your data folder).

### Show them on the sequence

Open the Display panel (**Filters**, `Ctrl+Shift+F`, [chapter 9](#chapter-9)) and tick **Restriction sites** (off by default). The arrow beside it unfolds the criteria.

![The restriction sites criteria in the Display panel, with 2 numbered areas](images/restriction_annotated.png)

- **1 · Restriction sites.** The switch. There is also a quick toggle in the toolbar (right-click it for the panel).
- **2 · The criteria.** All must hold:
    - **Sites**: how many times the enzyme cuts, from … to … (`any` = no limit; 0 to 0 shows the enzymes that do not cut)
    - **Size**: bases of the recognition site
    - **Palindromic**: Any / Yes / No
    - **Type IIS**: Any / Yes / No
    - **Ends**: Any / 5′ / 3′ / Blunt
    - **Needs methylation**: No (default) / Any / Yes
    - **Owned**: Any / Yes / No
    - Presets: **Unique 6+** (cuts once, site of 6 bases or more: the default), **Type IIS**, **All sites**.
- If more than **1,000** sites match, none are drawn and an amber line says so (narrow the criteria).
- The criteria belong to the open file and are saved in a `.dnatelier` project.

**How a cut looks.** In the sequence view the enzyme's name stands above the bases with a tick at the cut. In the map there is a tick and a name. **Hover** one: a small picture of both strands pulled apart at the cut (overhang bases coloured), and a line: the notation (`G^AATTC`), `blunt ends` or `5′ overhang 4 nt`, `Type IIS, cuts N nt after the site`, the position of the site and of each strand's cut. **Click** an enzyme in the map to select its recognition site.

<a id="c14-s2"></a>

## 2. Restriction Digest

**Digest** in a pane's view picker opens it as a pane of its own, which is what the picture shows; its ticked enzymes are saved in a `.dnatelier` project. It never changes the sequence.

![The Digest view with AatII and BamHI ticked, with 5 numbered areas](images/digest_annotated.png)

- **1 · The filter.** A box (**Name or site**: it matches names, aliases and site text), the same criteria and presets as the Display panel but its own copy, starting at *every enzyme that cuts*. A line says `191 of the 252 common enzymes shown; 195 cut this sequence.`
- **2 · The enzyme list.** **Enzyme** (the box is the tick that puts it in the digest), **Sites** (how many here), **Recognition site**, **Ends** (`5′ 4 nt`, `3′ 1 nt`, `blunt`), **Owned**. Click a title to sort. A tick stays when the filter hides the enzyme.
- **3 · The fragments.** **Size (bp)**, **From**, **To**, **Ends** (`AatII – BamHI`), largest first. A circular sequence gives as many fragments as cuts. **Click a row** to select the fragment in every view and pin its two cuts.
- **4 · The virtual gel.** Lane 1 is the ladder, then one lane per digest, with the enzyme names above. Band height follows the log of the size; larger fragments are brighter. **Click the ladder** to choose another: `1 kb` (default), `1 kb Plus`, `100 bp`, `100 bp Plus`, `50 bp` (generic ladders, not a maker's exact list).
- **5 · The digests.** One tab per digest, **＋** adds another lane to the same gel (`Digest 2`), a tab's **✕** closes it. A tab is named after its enzymes.
- Cuts of a digest are drawn on both strands even when the Restriction sites switch is off.
- If the ticked enzymes cut more than 1,000 times: none of the cuts are drawn, only the 1,000 largest fragments are listed (the gel shows them all).
- No button saves the gel or the table.

<a id="c14-s3"></a>

## 3. From the command line

`DNAtelier-cli sites FILE.gb [--enzymes A,B] [--min-sites N] [--max-sites N] [--digest A,B]`

Read-only, one JSON answer. By default the unique cutters with a site of 6 bases or more. `--enzymes` lists
exactly those (aliases accepted), whatever their count. `--digest` gives the fragments of those enzymes together
(`size`, `start`, `end`, `left`, `right`, largest first; a circular single cut has `start` > `end`); an enzyme
that does not cut is left out of the digest, with a warning. The enzyme list is the same 252 as the window's.
<a id="chapter-15"></a>

# Chapter 15: Cas9 and Cas12a guides

<a id="c15-s1"></a>

## 1. What the Spacer Finder does

It lists the places in your sequence where a **CRISPR nuclease** can cut, each with its guide (the *spacer*), a simple quality score, and how many **other** places the same guide would match. You choose a guide, and DNAtelier marks it as a feature.

Open it with **Spacer Finder** in a pane's view picker: a pane of its own, which is what the picture shows, and it follows your edits about 0.4 s later. There is no keyboard shortcut.

![The Spacer Finder after Find guides and Check specificity, with 5 numbered areas](images/spacer_annotated.png)

- **1 · What to look for.**
    - **Nuclease** ([section 2](#c15-s2))
    - **Look in**: *Selection (else the whole sequence)* (default) or *Whole sequence*
    - **Count sites up to**: 1 to 4 mismatches (default 3)
    - **Find guides**
    - Changing the nuclease or *Look in* searches again by itself.
- **2 · The background genome.** `Background genome: none set (Primers > Options), so only this sequence is checked`, or the genome's name, shared with the Primers tool ([chapter 10](#chapter-10)). **Genome options…** opens the Primers options.
- **3 · The guides.** One row per site ([section 4](#c15-s4)).
- **4 · The buttons.** **Check specificity** and **Add selected as feature** ([section 5](#c15-s5)).
- **5 · The status line.** What was found, what was checked, and what to do next.

<a id="c15-s2"></a>

## 2. The nucleases

| Nuclease | PAM | Guide | Where the PAM is | The cut |
|---|---|---|---|---|
| **SpCas9 (NGG, 20 nt)** | `NGG` | 20 nt | after the guide (3′) | 3 bp from the PAM, inside the guide; both strands at the same place (blunt) |
| **SaCas9 (NNGRRT, 21 nt)** | `NNGRRT` | 21 nt | after the guide | 3 bp from the PAM, blunt |
| **Cas12a (TTTV, 23 nt)** | `TTTV` | 23 nt | before the guide (5′) | staggered: one strand after base 18 of the guide, the other after base 23 (a 5-base 5′ overhang, away from the PAM) |

- The PAM is matched with IUPAC codes (`N`, `R`, `V`). Both strands are always searched.
- The list is fixed: there is no custom PAM and no guide-length box.
- The Cas12a cut positions are generic; AsCas12a and LbCas12a differ a little, so check yours.

<a id="c15-s3"></a>

## 3. Where it looks

- With a **selection** of one base or more, only the selection (it may run through the origin of a circular sequence). With none, the whole sequence.
- A whole sequence longer than **2,000,000 bp** is refused: `select a region first`.
- On a circular whole sequence, sites across the origin are found. A selection is not wrapped.
- Stretches with `N` or an ambiguity code: no guide is listed over them, and the status line says how many bases were skipped.

<a id="c15-s4"></a>

## 4. The guides table

- **Position**: 1-based start–end, the PAM included (a site across the origin has its end below its start).
- **Strand**: → or ←.
- **PAM and guide 5′→3′**: `guide PAM` for the two Cas9s, `PAM guide` for Cas12a.
- **Cuts after base**: the cut position on the top strand.
- **GC**: percent of the guide.
- **Score**: 0 to 100, a **checklist, not a prediction of activity** (it is not Doench Rule Set 2). It starts at 100 and loses points for:
    - GC below 25 % or above 80 %: −40
    - otherwise GC below 40 % or above 70 %: −15
    - `TTTT` in the guide (it stops transcription from a U6 promoter): −40
    - a run of 5 or more identical bases: −15
    - Hover a cell to see the notes. 70 or more passes. Use it to drop poor guides, not to rank good ones.
- **Here**: how many *other* sites in this sequence match the guide with 0, 1, 2, 3 mismatches (up to *Count sites up to*), written `0/1/2/3`. The guide's own site is not counted. `–` means not checked yet.
- **Genome**: the same in the background genome. With no genome the header says `Genome (no reference)` and the column stays empty. Mismatches are counted in the guide only; the PAM must fit exactly.
- **Verdict**: ✓ ok, **?** warning, ✗ problem, **·** information.
    - ✗ another **perfect** site in this sequence, or more than one perfect site in the genome (one is the guide's own); or a site with **1 mismatch away from the PAM** (none in the *seed*, the 12 bases next to the PAM), which Cas9 cuts almost as well as the guide's own site
    - **?** a site with 1 or 2 mismatches here or in the genome (when a site has none in the seed the verdict says how many); a place next to an `N` in the DNA that could be another site (not counted); or a score under 70
    - ✓ `no other site up to 2 mismatches`
    - Sites with 3 or 4 mismatches are counted and shown, but do not change the verdict.
- **Order**: first by score (best first, then position), at most the **best 300** (the status line says so). After a specificity check: ✓ before **?** before ✗, then score, then position. Click a title to sort; right-click Strand, Here, Genome or Verdict to keep only some values.
- **Click a row** to select the site on the sequence, scroll every view to it and draw the cut. The mark has a tooltip `gRNA <first 8 bases>` showing the guide, the PAM and the cut. It goes when you search again or close the tool.

<a id="c15-s5"></a>

## 5. Checking specificity

- **Where it looks**: the **whole** open sequence (not only the selection) and the **background genome** (every record of a multi-FASTA file), both strands, across the origin. It runs in Rust, about tens of milliseconds per guide for a bacterial genome.
- **Automatically**: when a background genome is set, the first **100** guides are checked right after *Find guides*, in the background, ten at a time. The table fills as it goes, a progress bar shows `N of M guides checked`, **Cancel check** stops it. A new search discards a check in progress.
- **Check specificity**: checks **all** the listed guides (up to 300), here and in the genome if one is set. This is the only check when there is no genome. When done: `77 of 92 guides have no other site up to 2 mismatches.`
- The genome is chosen in **Primers > Options** ([chapter 10](#chapter-10)), the same as the toolbar's **Background genome** box.

<a id="c15-s6"></a>

## 6. Use a guide

- Select one or more rows (with none selected, the current row), then **Add selected as feature**, or right-click > **Add as feature** / **Add selected as features (N)**.
- It adds a `misc_feature` over the guide and its PAM, on the right strand. Its label is `gRNA <first 8 bases>`; its note reads `SpCas9 guide <sequence>, PAM <pam>; cuts 3 bp from the PAM, before base N; checklist score 100`. A qualifier lets DNAtelier redraw the protospacer, the PAM and the cut.
- It is one undo step, and the first new feature is selected. It changes no base, so the DNA lock does not matter ([chapter 3](#chapter-3)).
- The tool does **not** make primers or oligos from a guide. To order them, right-click the table for **Copy Rows** and take the guide from there, or copy it from the feature's note and use the New Primer dialog ([chapter 10](#chapter-10)).

<a id="c15-s7"></a>

## 7. Good to know

- The score is a rule-of-thumb checklist. A good score does not predict cutting efficiency.
- Specificity is always counted on the whole open sequence, even when you searched only a selection.
- Editing the sequence while a check runs makes its result stale: it is discarded.
- A circular sequence shorter than one site is not searched.
- The tool's choices (nuclease, mismatches) are not saved between sessions, and are not in Tools > Settings; only the background genome is (in Primers).
- If you use these results, cite the nuclease papers (Help > Citations lists them: Jinek 2012, Hsu 2013, Ran 2015, Zetsche 2015).

<a id="c15-s8"></a>

## 8. From the command line

`DNAtelier-cli guides FILE.gb [--nuclease SpCas9|SaCas9|Cas12a] [--region START..END] [--max-mm N] [--top N] [--no-genome]`

- `--nuclease`: default SpCas9, case ignored; an unknown name is an error that lists the choices.
- `--region`: 1-based, inclusive; START > END goes through the origin of a circular file. Default: the whole sequence (over 2 Mb needs `--region`).
- `--max-mm`: default 3, from 1 to 4; beyond the limits it is used with a warning, for that run only.
- `--top`: default 300, at least 1; only the top N guides are listed and checked (a warning says when more were found).
- `--no-genome`: skip the background genome.
- The answer has `settings`, `caps` (warnings), `guides_found`, and `guides`, each with `rank`, `start`, `end` (1-based, PAM included), `strand` (1 or −1), `guide`, `pam`, `gc`, `score`, `cut`, `other_sites_here` and `other_sites_genome` (lists whose index is the number of mismatches; `null` with no genome), `distal_sites_here` and `distal_sites_genome` (the same counts of the sites with no mismatch in the seed, the 12 bases next to the PAM), `places_next_to_n`, `mark` (ok / warn / bad) and `verdict`. The command line checks **every** listed guide (no limit of 100).

<a id="chapter-16"></a>

# Chapter 16: Local Align and multiple alignment

<a id="c16-s1"></a>

## 1. Local Align

Open it with **Local Align** in a pane's view picker, or with **Ctrl+Shift+B**, which opens the same pane. **Tools > Align Clipboard…** does it on the DNA you just copied.

![Local Align after a query of two pieces, the second one inverted, with 5 numbered areas](images/local_align_annotated.png)

- **1 · The query.** Paste bases or FASTA (the first record is used; spaces, digits and `-` are dropped; U becomes T). Up to **200,000 bp**, at least 4. **Paste from clipboard**, **Clear**, and a live length.
- **2 · Search in**: **This sequence** or **Folder**, and **Align**. The ☐ **Compare with a second sequence** turns on a second box ([section 1](#c16-s1).1).
- **3 · The tabs**: *Hits in this sequence*, *Folder results*, *Multiple alignment* ([section 2](#c16-s2)); *Alignment* and *Dot plot* appear in the paired mode.
- **4 · The hits**, in **query order**, at most **30** (a weaker one may be left out; the status says so).
    - **Strand**: `forward`, or `↺ reverse complement (inverted)` (a purple row).
    - **Identity**, **Score**, **Differences** (`2 mismatches, 0 ins, 1 del`).
    - **Before this piece** says how it follows the last: `contiguous`, `insertion in the query`, `deletion from the query`, `unmatched query in place of template`, `inversion breakpoint (strand changes)`, `template jumps back (duplication or pieces out of order)`.
    - A line above the table sums it up. **Copy results**, **Clear hits**.
- **5 · The status line.** For example `3 hits.` or `Time limit reached: hits may be missing`.
- **Click a row** to select that piece on the sequence. The Alignment view opens and frames the pieces, with a **Query hits** row per alignment (labels like `#1 → 99.6 %`, `#2 ↺ 97.0 %`); click a bar or label to pick the same row in the table. Any edit of the sequence clears the hits.
- Pieces and weak spurious matches: a short, low-identity piece (as in row 2 of the picture) can appear: judge it by its identity.
- The time limit for one search is in Settings ([chapter 5, section 4](#c5-s4)).
- Local Align treats the sequence as **linear**: a piece across the origin of a circular file is shown wrapped, but gaps across it are not.

### 9.1 Compare with a second sequence

- Fill box B and press **Align**: `A N bp, B M bp: P % identity over W columns`, drawn in the *Alignment* tab.
- The **Dot plot** tab lists the stretches both share: **Shared ≥** (8–500, default 12), **Mismatches** (0–3), **Plot window**, **Find**. Kind is *Direct* or *Inverted*. Blue dots: direct; red: inverted. Putting the **same sequence in both boxes finds its repeats.** Limits: first 1,000,000 bp, 500 stretches, 300,000 dots (a note says when capped).

### 9.2 A folder

- Pick **Folder**, **Browse…**, **Align**: every record of every GenBank, `.dna` and FASTA file in it and below, with a progress bar and **Cancel**.
- Columns: File, Record, Position, Strand, Identity, Length; best first, at most 5 per file. Double-click opens that file with the match selected.

<a id="c16-s2"></a>

## 2. Multiple alignment

- The **Multiple alignment** tab of Local Align (its own tab, always there).
- **Sequences**: *Records of this file*, *Files…* (GenBank, EMBL, FASTA, `.dna`), or *Open sequence + selection*. **Align**. **Identity to**: the consensus or any one sequence.
- It aligns by itself when the file has several records of 30,000 bp or less in all.
- **Display**: names with their identity %, a ruler every 10 columns, one row per sequence, a **Consensus** row (a gap where gaps are over half the rows).
    - Conservation shading: 100 % green, 75 % or more yellow-green, 50 % or more orange, below 50 % none. Gaps are grey `-`.
    - **Click a column** to put the cursor at that position of the open sequence and see every sequence's position. **Drag** to select the columns' bases.
- **Built-in aligner**: every sequence is laid out on the first one (the reference), up to 200,000 bp each. Stretches that moved, are inverted or are copied are found at any distance, and a circular sequence is read from the base that lines up with the reference's start. A strip under a row marks its blocks that are not in place: **moved** orange, **inverted** red (shown reverse-complemented under the bases it matches), **duplicate** blue, **unmatched** grey (shown as an insertion). Clicking a column names the block of each row. A **synteny plot** above the alignment draws each sequence as a bar on one scale, its blocks in the colour of the stretch of the first sequence they match (inverted blocks under the bar, unmatched ones white), Hover a block to outline it and draw lines that follow its stretch row by row, from the first sequence down to it (hover a stretch of the first sequence: down every row); the lines lean to a moved block and cross at an inverted one. A legend under the alignment names the underline colours. Click a block to see it in the alignment; drag the splitter to resize or hide the plot. A stretch the reference lacks is an insertion in each row that has it. For a reference-free alignment use MAFFT or Clustal Omega: the Terminal view's *Multiple alignment* pipeline (WSL on Windows).
- Demo: `demo/pBAD30_eilR.gb` with `demo/pFG051_Chlor.gb`.

<a id="c16-s3"></a>

## 3. From the command line

- `DNAtelier-cli align PLASMID.gb QUERY [--time-limit SECONDS] [--threads N]`: `QUERY` is bases or a file.
  JSON `summary` and `pieces[]` (`query_start`, `query_end`, `start`, `end`, `strand`, `identity` 0-1, `score`,
  `mismatches`, `insertions`, `deletions` with their lists, `before`). Up to 30 pieces.
- `DNAtelier-cli msa A.gb B.gb [...] [--out ALIGNED.fa]`, or one multi-record file: `width`, `consensus`,
  `warnings`, `sequences[]` with `circular`, `identity_to_first`, `blocks` (`kind`: in place, moved, inverted,
  duplicate, unmatched) and `aligned`. It never overwrites a file.
- `DNAtelier-cli repeats A.gb [B.gb] [--min-len N] [--mismatches N]`: the Dot plot's engine, the stretches
  shared inside one sequence or between two. Unlike the window, it also matches through the origin.
<a id="chapter-17"></a>

# Chapter 17: ORFs, recoding and codon usage

<a id="c17-s1"></a>

## 1. Detect ORFs

Open it with **Detect ORFs** in a pane's view picker: a pane that follows your edits, which is what the picture shows. There is no shortcut.

![Detect ORFs on the demo plasmid, 4 numbered areas](images/orfs_annotated.png)

- **1 · Minimum length**: 10 to 5000 amino acids (default **100**), the stop not counted. The table reloads about 0.3 s after a change.
- **2 · The table.**
    - **Location**: `521–1,381` (1-based).
    - **Strand**: → or ←.
    - **Length (aa)**.
    - **Annotation**: `predicted`, or `→ Ampicilin (annotated)` when a CDS on the same strand already has the same stop. Click the name to select that feature.
    - Click a *predicted* row to select the ORF and scroll to its start.
- **3 · Add selected as CDS features**: adds a `CDS` for each selected row not yet annotated, labelled `ORF N aa`, with `codon_start` 1. The window stays open.
- **4 · Find in translations**: a protein motif such as `MKKL` (letters only; `X` matches only `X`). It searches the translation of every CDS, then every listed ORF that is not annotated. A list under it reads `<name>: <motif> at aa N`; click one to select its codons. It stops at 500 matches and says so.
- **What it finds**:
    - **Both strands**, all 3 frames each.
    - **`ATG` to a stop** only, by default. The **genetic code** (stops) and **Allow alternative start codons** (also `GTG`, `TTG`, `CTG`, `ATT` and the table's others) come from Settings, not from this window.
    - After each stop, **only the longest ORF** is listed: nested ORFs and later in-frame starts are not.
    - On a **circular** sequence it finds ORFs across the origin.
    - An ORF that runs off the end of a **linear** sequence is **not** listed.
- The table has no Copy or Export.

<a id="c17-s2"></a>

## 2. Recode a gene, or move it to another genetic code

One tool, **Tools > Recode CDS…**, works on the **selected CDS**. Right-clicking a CDS — in the Features table,
on the map or on the sequence — offers the same **Recode CDS…**.

### 9.1 Recode CDS

![The Recode dialog, with 6 numbered areas](images/recode_annotated.png)

- **1 · Genetic code** and **Codon usage table** (the one in use is the default), then **Method**:
    - **Frequency matched** (default): each codon is picked in proportion to the table, so no long run of the best codon.
    - **Highest frequency**: always the most used codon.
- The codons are chosen under the target genetic code, so the protein stays the same (a TGA read as Trp under code 4 is written TGG for the standard code). A codon the target reads as a stop is never used inside the gene.
- **2 · Avoid sites**: tick restriction enzymes whose sites must not appear in the recoded gene.
- **3 · The rules**:
    - ☑ **Keep GC between** 35 % and 65 % **in every** 50 bases
    - **No run of more than** 5 identical bases
    - ☑ **No internal ribosome binding site** (`AGGAGG`)
- **4 · The side panel**: the DNA before and after, and the protein under both codes. It redraws on every change of an option (in the background: the report says Working… and Apply waits), up to a CDS of 30,000 bases; the window opens wide enough to show it without a horizontal scrollbar.
- **5 · The report**: `115 codons of 193 changed · GC 61.1 % → 53.5 % · the protein is identical.` Rules that could not be met are listed, up to 6. A stop gained inside the gene (a codon that cannot change, read as a stop by the new code) (the gene would be cut short) is shown in red.
- **6 · Apply**: writes the new bases over the CDS and sets its `/transl_table` (`Ctrl+Z` undoes it; the bases and the qualifier are two steps, and a CDS across the origin takes more).
- **It refuses** a CDS that is not a whole number of codons, has bases other than `ACGT`, or is a **join**. A codon with a `/transl_except` is kept as written and reported.
- With no codon usage table yet, it says so and stops (see [section 4](#c11-s4)).

<a id="c17-s3"></a>

## 3. Good to know

- The **Protein view is marked WIP**.
- **Detect ORFs** and the **Protein view** have no options of their own: their Settings pages lead to the genetic code.
- The code is **not saved in a GenBank file**: open a file made for a special code with that code selected (a CDS with `/transl_table` is fine).
- **CDS across the origin** of a circular sequence: an ORF there is translated only up to the origin and is never shown as annotated; the Protein view treats such a CDS as linear.
- Some messages still say **Tools > Settings > Codon usage**, which is not a page: the table is chosen under **Tools > Settings > General > Genetic code**, or in **Codon tables…**.
- The in-app help says the properties are shown above the letters. They are below.
- Detect ORFs and Recode are the same code the command line runs: a result you get here is the result an agent gets.

<a id="c17-s4"></a>

## 4. From the command line

- `DNAtelier-cli codon check|run PLASMID TARGETS.csv [flags]`. `TARGETS.csv` has two columns, `id,feature`;
  the feature is a CDS name or `#INDEX`. **`check`** writes nothing; **`run`** writes one `<id>.gb` per row,
  `primers.csv`, `report.jsonl` and `settings.json` in a new folder (`--out`, default `PLASMID_codon`).
- Flags and defaults:
    - `--usage` (a table name or a CSV file; default: the one chosen in DNAtelier)
    - `--method "Frequency matched"` (or `"Highest frequency"`)
    - `--avoid` (a comma list of enzymes)
    - `--gc-low 35`, `--gc-high 65`, `--no-gc`, `--window 50`
    - `--max-run 5`, `--no-rbs`
    - `--seed 1`, `--tries 1` (1 to 50: seeds `seed` to `seed+N-1`, keeping the fewest unmet rules)
- Per row: `codons`, `codons_changed`, `gc_before`, `gc_after`, `warnings`, `seed_used`, `sequence`,
  `genetic_code`, `strand`. The CDS's own table is used, as in the window.
- `DNAtelier-cli search PLASMID QUERY --protein`: the protein motif search of the search bar.

**Detect ORFs has no command.** Use `inspect` for the CDS features a file already carries.
<a id="chapter-18"></a>

# Chapter 18: Detect Features and Plasmid Checkup

<a id="c18-s1"></a>

## 1. Find the features a file lacks

**Detect Features** in a pane's view picker, or `Ctrl+Shift+A`, looks for known parts (promoters, terminators, origins, tags, resistance genes…) in your sequence and lists the ones that are not annotated yet.

![The Detect Common Features window with 6 numbered areas](images/detect_annotated.png)

- **1 · The sequence.** Click a row on the right and the bases it would annotate are selected here.
- **2 · The results.** One row per hit, with a box to tick:
    - **Name**, **Type**, **Location** (`start–end →` or `←`)
    - **Identity** (% of identical bases; a coding part may also match as a protein)
    - **Strength** (where the source gives one)
    - **Source** (which database the part came from)
    - **Found by**: `DNAtelier`, `pLannotate` or both
    - **In the file**: `new`, `annotated`, or `annotated the other way` (the file has it on the opposite strand)
    - Click a title to filter or sort.
- **3 · The summary.** `23 features found (4 by DNAtelier, 18 by pLannotate, 3 by both), 20 not annotated yet (ticked).`
- **4 · Sources.** Which parts libraries are looked in ([section 5](#c9-s5)).
- **5 · Settings…** Opens the page of this tool ([chapter 5, section 4](#c5-s4)): the minimum DNA and protein identity, the shortest part, and pLannotate on or off.
- **6 · Add ticked features.** Adds the ticked rows to your sequence, as one undo step. Each gets a `/note` saying where it came from (`detected: 100 % identity to …`).

What is ticked at the start: every **new** hit; a hit found **the other way round** for a CDS, promoter, RBS or primer binding site (adding it turns your feature around, keeping its name and notes). Terminators, origins and `misc` types are listed but left unticked, as they are often a judgement. A hit counts as *annotated* when the file has the same type on exactly the same bases (and the same strand, for a CDS).

Two engines work together:

- **DNAtelier's own search** in the Features Database ([section 5](#c9-s5)): offline, both strands, through the origin, in a moment. Coding parts are also searched as protein, with the genetic code of the toolbar.
- **pLannotate** (optional; Barrick lab, *Nucleic Acids Res* 2021): a separate program with bigger databases. It is installed once, in WSL on Windows (the **Install pLannotate…** button appears when it is missing; it downloads several hundred MB and takes minutes). It runs on this computer on sequences up to 50,000 bp. If it is missing or fails, only DNAtelier's own search is used, and the summary says so.

On a file with several records the window also searches the other records; ticked hits there are written straight into the file (it asks first, answer *No* by default).

Detecting needs no network.

**Related tools in the Tools menu**

- **Detect ORFs…**: open reading frames ([chapter 11](#chapter-11)).
- **Plasmid Checkup (expression of each CDS)…**: should each gene be expressed? ([below](#c18-s2)).

<a id="c18-s2"></a>

## 2. Plasmid Checkup

**Plasmid Checkup**, in the *Tools* group of a pane's view picker, traces the transcription units of a construct and says, for each CDS, whether it should be expressed. When the tab has no map or sequence pane, picking it adds one of each beside the checkup. It is a check of the *design*, not of expression levels: terminators leak, and predicted elements are only motifs.

- **The verdict of a CDS**, one per host:
    - *Expressed*: a promoter upstream on its strand, no terminator in between, and the signals its host needs.
    - *Likely*: it relies on a *predicted* promoter or RBS, or on a weak RBS / Kozak.
    - *Unlikely*: no RBS, the transcription start after the RBS, no polyA signal, no start or stop codon, or a stop codon inside.
    - *Not expressed*: no promoter upstream on its strand, a terminator before it or inside it, or a Pol III promoter.
- **The hosts.** *Bacteria* is always judged. *Eukaryotic cells* is judged too when the plasmid has a eukaryotic promoter (CMV, EF-1α, CAG, SV40, PGK, GAL1, TEF…). Each kind of unit ends at its own kind of terminator: a bacterial unit reads through polyA signals and yeast terminators; a eukaryotic one reads through bacterial terminators and ends at a polyA signal (or a yeast terminator). A eukaryotic CDS needs a Kozak context (a purine at −3, G at +4) instead of an RBS.
- **Transcription units.** A unit runs from a promoter to the first terminator downstream on the same strand (all round a circular plasmid, or to the end of a linear one, when there is none; every CDS on that strand is then reached, and those more than 3 kb away get a note). One tree lists the units, each with the CDSs it carries and their verdict per host, then the CDSs no unit reaches (*Not transcribed*). Select a row to select it in the file's views.
- **What it reads.** The annotated promoters, terminators and RBS (and `regulatory` features with that class), the promoters and terminators of the parts library ([section 5](#c9-s5)), and, in sequences up to 300 kb, motifs it finds itself: σ70 promoters (−35 `TTGACA`, −10 `TATAAT`), intrinsic terminators (a G-C rich hairpin and a T tract) and Shine-Dalgarno sites. The notes say what a promoter needs (IPTG for lac / tac / trc, arabinose for araBAD, aTc for tet, T7 RNA polymerase for T7…) and whether the plasmid carries the regulator.
- **How a unit is drawn.** While the checkup is shown, the units and the library or predicted elements it found are drawn in the file's views as *temporary* features (under the Display filter; not saved, not in the table or the History; they can be selected and hovered, not edited; they go when the tab is hidden). A unit is a thin line over its promoter, a thicker one from the transcription start, and a **T bar** where a terminator stops it (an arrowhead when nothing does: it runs on). Overlapping units each start at their own promoter, in lanes of their own.
    - A **+1** is written only when the base is known: an annotated TSS (a `TSS` feature, or one named "+1", "TSS" or "transcription start", inside the promoter or up to 50 bp after it), or a T7 / T3 / SP6 promoter (+1 is the base after its conserved box). Elsewhere the start is estimated (the promoter's 3′ end, about 7 bp after a predicted −10 box): the line widens there with no "+1", and the notes say "+1 estimated".
    - A unit's name says how it ends, for bacteria: *intrinsic* (a hairpin and T tract were found) or *rho-dependent?* (an annotated terminator with no such hairpin: rho-dependent, or not a terminator at all). Eukaryotic units end at a polyA signal.
- **Replication origins.** A table names each origin (pUC, pMB1 / ColE1, p15A, pSC101, R6K, RK2, RSF1010, pBBR1, F, f1, SV40, 2µ, ARS / CEN…), where it replicates, its usual copy number and what it needs (R6K: a *pir*+ host), and warns when there is no bacterial origin or two of the same incompatibility group.
- **Add to the file.** *Add units to the document* adds the units as `mRNA` features, and the ticked library or predicted elements can be added too. A unit carries a `/DNAtelier_tu` qualifier that only DNAtelier reads (other programs see an ordinary mRNA; GFF3 and the NCBI table leave it out). Nothing changes in the file until you add.
- **Settings…** opens the page of this tool ([chapter 5, section 4](#c5-s4)). From the command line: `checkup` ([chapter 21](#chapter-21)).

<a id="c18-s3"></a>

## 3. From the command line

- `DNAtelier-cli annotate FILE.gb [--kinds a,b] [--min-dna N] [--min-protein N] [--min-length N]
  [--no-plannotate] [--add NEW.gb]`: the hits as JSON (`name`, `kind`, `start`, `end`, `strand`, `identity`,
  `already_annotated`, `annotated_other_way`, `found_by`, `source`). `--add` writes a copy with the new features
  (the reversed ones turned round), never over an existing file.
- `DNAtelier-cli checkup FILE.gb [--min-promoter N] [--min-stem N] [--rbs-reach N] [--no-predict]
  [--no-library]`: `hosts`, `cds[]` (`verdict`, `best_host`, `reasons`, `hosts{}`), `elements[]`, `origins[]`,
  `origin_notes` and `note`, the same verdicts the panel shows.
- `--no-predict` leaves out the motif predictions and `--no-library` the parts library, so what is left is only
  what the file itself says.

Values given here are for that run only.
<a id="chapter-19"></a>

# Chapter 19: Synthesis

<a id="c19-s1"></a>

## 1. Test Synthesis

Right-click selected bases > **Test Synthesis…**, or **Synthesis** in a pane's view picker (Tools). It is a scratch sequence: your files are not changed.

![The Synthesis tab, with 4 numbered areas](images/synthesis_annotated.png)

- **1 · The scratch sequence.** Type, paste, or fill it with the buttons.
- **2 · The buttons.** **Paste**, **Use selection**, **Use whole sequence**, **Clear**, and a base count.
- **3 · Synthesis Success Calculator** (Halper, Hossain and Salis, 2020; a random forest). It runs on this computer and sends nothing. It predicts whether a company will make the fragment quickly, from its size, GC, longest repeat, hairpins and Tm; the table lists the measures, and hovering a row marks where it was counted. About 10 s per 1,000 bases. **Run** / **Cancel**. It needs ViennaRNA: **Install ViennaRNA…** appears when it is missing (a download of 2 to 14 MB from pypi.org; nothing of your sequence is sent). The sequence is read as a straight, linear piece.
- **4 · The IDT complexity screen.** Needs your own IDT API account (username, password, client id, client secret). It sends the bases and your login to idtdna.com **only** when you press **Check with IDT** and confirm. **Remember these in …** keeps the login in your system's store; **Forget my login** removes it. This part has not been checked against the live IDT service.

<a id="c19-s2"></a>

## 2. From the command line

`DNAtelier-cli synthesis A.gb [--region START..END]`

One JSON answer from the same Synthesis Success Calculator. It needs ViennaRNA, accepts only `A C G T`, reads a
straight piece (a warning says so for a circle) and takes about 10 s per 1,000 bases, so test a region rather
than a genome. The answer has `probability`, `predicted_quick_synthesis`, and the nine measures with the
`places` where each was counted.

IDT's own complexity screen is in the window only: it sends the sequence and your login to idtdna.com.
<a id="chapter-20"></a>

# Chapter 20: NCBI, the Terminal and mapping reads

<a id="c20-s1"></a>

## 1. Import from NCBI

File > Import > DNA > From NCBI (Nucleotide)…, or **Import from NCBI…** on the Welcome page.

![The Import from NCBI dialog with 4 numbered areas](images/ncbi_annotated.png)

- **1 · Database.** *Nucleotide / genome (GenBank)* or *Protein*.
- **2 · Search box.** An accession (`NC_000913.3`, `U00096.3`, `P69905`) or words (`pUC19 cloning vector`). **🌐 Search** lists up to 25 records, with these columns:
    - Accession
    - Title
    - Length
    - Organism
    - Updated
- **3 · Save as file…** Writes the record to a file without opening it. (**Open** opens it as an unsaved file.)
- **4 · NCBI API key.** Optional: 10 requests a second instead of 3.

Good to know:

- Only your search words (or accession) are sent to NCBI. Nothing else leaves your computer.
- A record longer than 20 million bases asks first. One longer than 100 million bases is not fetched here.
- A genome to check primers against is a different dialog: Import > DNA > Background Genome from NCBI… (see [chapter 10](#chapter-10)).

> **Import > DNA > Background Genome from NCBI…** is a second, smaller dialog. Search it by organism
> (`Escherichia coli K-12`) or by assembly accession (`GCF_000005845.2`); the table gives **Organism**,
> **Assembly** and **Level**. The genome it downloads is kept in DNAtelier's own folder, so it is fetched once
> and then chosen from the toolbar's **Background genome** box, where primers and guides are checked against it
> ([the Primers view](#c10-s6)).

<a id="c20-s2"></a>

## 2. The Terminal

Everything external DNAtelier runs (mapping, assembly, multiple alignment) goes through the **Terminal** view, so you see, copy or change every command. Pick *Terminal* under *Tools* in a pane's view picker, then choose the recipe you want: *Align reads* maps a set of reads onto a sequence. It is marked WIP. On Windows it runs in WSL; elsewhere in bash. Each Terminal pane has its own session.

- **Layout.** The pipelines are on the left, a bash session on the right. In the session, `$REF` is this file as FASTA (all its records, as on screen, rewritten before each command) and `$DOC` is its file. `Up` / `Down` recall earlier commands; **Stop** ends the running command and every program it started; **+ file** inserts a quoted path.
- **`open <file>`** brings a result back: a BAM, VCF, GFF or BED becomes a track of the Alignment view (opened in a view tab of its own when there is none); an aligned FASTA fills the Multiple alignment tab of Local Align (`open --msa` forces it); a FASTA or GenBank file opens as a new file; anything else (an HTML report) opens in your browser.
- **The pipelines** are forms with a *Preset* for the common cases and the options under *Advanced*:
    - **Align reads**: clean the reads (fastp for short reads, filtlong for long ones), map with bwa mem or minimap2, then a sorted, indexed BAM opened as a track on the file mapped against (this one, another open one, or a FASTA / GenBank file).
    - **Assemble (Unicycler or Flye)**: Illumina, Nanopore or hybrid; the same cleanup, then Unicycler (Illumina only, hybrid) or Flye (*Nanopore only*), then QUAST; the contigs open as a new file. *Assembler* under *Advanced* picks the other one.
    - **Multiple alignment**: MAFFT (auto or L-INS-i) or Clustal Omega, on this file's records and any files you add.
- **What a run leaves.** A folder `<output>_run/` beside its output, with the inputs, `command.txt`, `log.txt` and the tools' reports; at the end a short QC summary (reads kept, % mapped, N50) and clickable links to the reports.
- **Install tools** creates or extends the conda environment `dnatelier-tools` (bioconda) inside WSL's conda (several hundred MB). The same install is offered by the banner at the top of the Terminal and by **Help > Run Setup Again…** ([chapter 5](#chapter-5)).
- **While a command runs**, a grey line under the output says how long it has run, its latest output (a progress bar as it is now) and how long ago that came: a step that prints nothing for minutes (conda working out versions) is still alive. The tools' colours are shown; `log.txt` keeps the plain text.

<a id="optional-tools"></a>

### Setting up the Optional tools

The **Optional tools** are the programs DNAtelier runs beside itself but does not ship: the Terminal's mappers, assemblers and aligners, and pLannotate ([chapter 18](#chapter-18)). They are installed once. When something is missing, a banner at the top of the Terminal says what, with the button that fixes it. On Linux and macOS only step 4 applies.

1. **WSL (Windows only).** The tools run in WSL, a Linux inside Windows. Press **Install WSL…** in the banner (or in **Help > Run Setup Again…**). Windows asks for an administrator's permission, then a black window installs WSL and Ubuntu: a few minutes. Without the button, the same is `wsl --install -d Ubuntu` in a terminal opened as administrator.
2. **Restart Windows** when that window says it is done.
3. **Finish Ubuntu's first start.** After the restart an Ubuntu window opens by itself (or open *Ubuntu* from the Start menu) and asks for a new UNIX username and a password. Choose any: they are only for Linux, and DNAtelier never asks for them. Close the window when it shows a `$` prompt.
4. **Install the tools.** Open the Terminal again and press **Install** in the banner. It checks the connection, downloads Miniforge (conda) if there is none, then installs the tools: several hundred MB, often 5 to 15 minutes. For several minutes conda works out versions and prints nothing; the grey line under the output keeps counting. The banner goes away when every tool is there.

When the banner names another problem, its text says what to do:

| The banner says | What to do |
|---|---|
| virtualization is turned off | Turn on Intel VT-x or AMD-V (SVM) in the computer's BIOS/UEFI settings, then try again. |
| Ubuntu has not finished its first start | Step 3. |
| the default distribution is Docker's | In a terminal: `wsl --set-default Ubuntu`. |
| cannot reach conda.anaconda.org | The Linux side has no internet (a VPN or a proxy often blocks it). Check the connection, then press Install again. |

An install that stopped half way is safe to run again: it picks up what is there.
- To try it without real reads, `python tests/fake_reads.py [plasmid] [folder]` simulates Nanopore and Element reads of a plasmid with typical cloning errors (mutations, indels, an inversion, a duplication, mixed populations), maps them with *Align reads*, and writes `truth.tsv` listing what was planted.

<a id="c20-s3"></a>

## 3. From the command line

- `DNAtelier-cli ncbi search|get QUERY [--db nuccore|protein] [--limit N] [--out FILE] [--allow-large]`:
  **the only command that uses the network.** Say which words it will send before sending them, and expect a
  large record to need `--allow-large`.
- `DNAtelier-cli wsltools status|install [--only plannotate|terminal]`: the optional tools that run beside
  DNAtelier. `install` downloads several hundred megabytes, so run it only when asked.

Mapping reads has no command of its own: the Terminal runs `bwa`, `minimap2` and `samtools` as you would in a
shell, and `DNAtelier-cli variants` reads the BAM they produce.
<a id="chapter-21"></a>

# Chapter 21: The command line and agents

<a id="c21-s1"></a>

## 1. What it is

![The window and the command line call the same code](diagrams/d6-cli.svg)

- A command line with **no window**: it runs the **same functions** as the windows, so a result on the command line is the result the window would give.
- Installed: **`DNAtelier-cli.exe <command>`**, in the install folder next to `DNAtelier.exe` (a console build of the same bundle).
- From the repository, run from its root: `.venv\Scripts\python.exe -m app.cli <command>`.
- **`skills list`** names every recipe; **`skills show <name>`** prints one (`skills show index` first).
- Answers are **JSON** on standard output. Problems are on standard error: a line beginning `ERROR:` and exit code 1.

<a id="c21-s2"></a>

## 2. The rules, in short

The full list is in `skills show index`. These are the ones that matter most.

- **You turn the user's data into the tool's strict input.** A table is a CSV with the exact column names of the recipe; another column is an error. Translate it when the meaning is clear, and ask when it is not.
- **Look before you write.** `inspect FILE.gb` first: length, topology, every feature with its position and strand, and the protein of each CDS.
- **`check`, then `run`** (the batch commands). `check` validates everything and computes nothing, and reports all the problems at once.
- **Show the settings before `run`.** `check` prints the effective settings (value, `min`, `max`, and where it came from). Show the ones that matter and wait for the user's OK.
- **Relay every warning.** A list cut short (`--top`, 500 repeats, 30 pieces of `align`, the 25 matches of `ncbi search`), a search that stopped, a sequence read only in part: each says so in `warnings`. A cut answer is not the whole answer.
- **An ambiguity never stops a row.** The tool picks a default and adds a warning to that row (`3 codons give Ala: used GCG, alternatives GCC, GCA, GCT`).
- **A bad row never stops the others** (except in `gibson`, which needs every fragment). A wrong header stops the run.
- **Names are yours; files are never lost.** The `id` of a row names its file. Two ids that would give the same file, or an unsafe character, are renamed (`a_2.gb`, `bad_id_.gb`) with a warning, and each record's `file` is the real name.
- **Inputs are never overwritten.** Outputs go to a new folder, or a new file: a name that exists is refused.
- **Do not invent what the user did not say.** If a request leaves out something the command needs (which CDS, which mutation, which scale), ask. The settings the user did not choose stay at their defaults; when a result is poor, say so and propose a change.
- **Limits.** Each adjustable setting shows its `min` and `max`. A value beyond them is used as given with a warning: pass one only if the user chose it, and repeat the warning.
- **Settings.** What is saved, what a flag overrides and how it is shown: [chapter 5, section 10](#c5-s10).

<a id="c21-s3"></a>

## 3. The commands

**Two kinds.**
- **Batches** (a table in, files out): `kld`, `pcr`, `recombineering`, `codon`, `gibson`. Each has `check` then `run`.
- **Analyses** (read-only, one JSON answer): everything else except the file commands. They write nothing unless you pass an output option (`--out`, `--add`, `--apply`).

| Command | What it does | In the window | Chapter |
|---|---|---|---|
| `skills` | the recipes | | |
| `inspect`, `feature`, `region` | features, one feature's bases and protein, a stretch of bases | the sequence and features views | 1, 5 |
| `kld` | primers and edited plasmids for a table of HGVS mutations | Assembly > KLD | 7 |
| `pcr` | primer pairs for a table of targets | PCR tab | 6 |
| `recombineering` | lambda Red: primers with homology tails, and the recombinant genome | Assembly > Recombineering | 7 |
| `gibson` | Gibson / HiFi assembly of a table of fragments | Assembly > Gibson | 7 |
| `codon` | recode CDS for a codon usage table | Recode CDS… | 10 |
| `sites` | restriction sites, and the fragments of a digest | Digest, Display panel | 7 |
| `guides` | Cas9 / Cas12a guides, ranked, with off-target counts | Spacer Finder | 8 |
| `search` | DNA (IUPAC), protein motif or name | the search bar | 4 |
| `repeats` | direct and inverted repeats, of one file or two | Local Align > Dot plot | 9 |
| `align` | where a query matches the plasmid | Local Align | 9 |
| `msa` | multiple alignment, identity, consensus | Local Align > Multiple alignment | 9 |
| `variants` | where a BAM's reads differ from the plasmid | Alignment view | 9 |
| `annotate` | find known parts | Detect Common Features | 5 |
| `checkup` | for each CDS, should it be expressed? | Plasmid Checkup | 5, 10 |
| `synthesis` | will a company make this fragment quickly? | Test Synthesis | 7 |
| `recap`, `print`, `track-features`, `signal-regions`, `hub` | tracks: recap, image, copy to features, regions above a threshold, hubs | Alignment view | 9 |
| `export` | write genbank, fasta, gff3, bed, tbl or proteins | Export menu | 2, 10 |
| `order` | a primer table as an IDT plate or a plain list | Primer Database | 6 |
| `split`, `merge` | one file per record, or join into one | | 2 |
| `ncbi` | search NCBI, or fetch one record | Import from NCBI | 2 |
| `wsltools` | status and install of pLannotate and the Terminal's tools | Run Setup Again | 11 |

<a id="annexes"></a>

# Annexes

<a id="annex-a"></a>

# Annex A: Every shortcut

<a id="aa-s1"></a>

## 1. Main window

`Ctrl` is `Cmd` on macOS; a few keys differ there.

The keys of each topic are with that topic: files in [chapter 2](#chapter-2), editing and the Sequence view in [chapter 3](#chapter-3), search in [chapter 4](#chapter-4), features in [chapter 9](#chapter-9), primers in [chapter 10](#chapter-10). The ones that belong to the window itself:

| Keys | Does |
|---|---|
| `F1` | Keyboard shortcuts (the menus, then one tab per panel) |
| `Ctrl+Tab`, `Ctrl+Shift+Tab` | Next / previous file tab |
| `Ctrl+1` … `Ctrl+9` | Go to that file tab (9: the last) |
| `Alt+Down`, `Alt+Up` | Next / previous record of a file of several records |
| `Ctrl+K` | Go to Sequence…: a filtered list of the file's records |


---

<a id="aa-s2"></a>

## 2. Opening and saving

| Keys | Does |
|---|---|
| `Ctrl+O` | Open a file |
| `Ctrl+N` | New sequence |
| `Ctrl+S` / `Ctrl+Shift+S` | Save / save as |
| `Ctrl+W` / `Ctrl+Shift+W` | Close the file tab / close the window |
| Drag a file onto the window | Open it |
| Drag a file tab | Change the order of the files |
| Right-click a file tab | Close, Close Others, Copy Path, Reveal in Folder, Move to New Window |
| **▾** after the file tabs | Every open file, with a filter box |
| `Ctrl+Shift+E` | Files side panel (View > Open Files > In a Side Panel) |


---

<a id="aa-s3"></a>

## 3. Editing

| Keys | Does |
|---|---|
| `Ctrl+Z` / `Ctrl+Y` | Undo / redo |
| `Ctrl+H` | History panel |
| `A C G T N` | Type bases |
| `Backspace` / `Delete` | Delete the selection, or one base before / after the cursor |
| `Ctrl+X` / `Ctrl+C` / `Ctrl+V` | Cut / copy / paste |
| `Ctrl+Shift+C` | Copy the reverse complement |
| `Ctrl+A` | Select everything |
| `Shift`+click, `Shift`+arrows | Extend the selection |
| `Home` / `End`, `Ctrl+Home` / `Ctrl+End` | Row start / end, first / last base |
| `Page Up` / `Page Down` | One screen |
| `Ctrl+G` | Go to a position |
| `Ctrl+Shift+L` | Lock / unlock the DNA |
| `Menu` or `Shift+F10` | Menu of the selection |
| `Ctrl+wheel`, `Ctrl+=` / `Ctrl+-`, `Ctrl+0` | Letters bigger / smaller / default |


---

<a id="aa-s4"></a>

## 4. Search

| Keys | Does |
|---|---|
| `Ctrl+F` | Go to the search box (selects what is in it) |
| `Enter` / `F3` | Next hit |
| `Shift+Enter` / `Shift+F3` | Previous hit |
| `Esc` | Clear the highlights, back to the sequence |


---

<a id="aa-s5"></a>

## 5. Features

| Keys | Does |
|---|---|
| `Ctrl+T` | New feature from the selection |
| `Ctrl+E` | Edit the selected feature |
| `Delete` | Delete the selected features (in the Features table) |
| Double-click a feature | Edit it |
| Click a feature | Select it everywhere |
| Right-click a feature | Delete, hide, edit, translation |
| `Ctrl+Shift+A` | Detect Common Features |
| `Ctrl+Shift+F` | Display panel |


---

<a id="aa-s6"></a>

## 6. Primers

| Keys | Does |
|---|---|
| `Ctrl+R` | New forward primer from the selection |
| `Ctrl+Shift+R` | New reverse primer from the selection |
| `Ctrl+Shift+P` | New primer… |
| `Ctrl+Shift+D` | Primer Database |
| `Shift`+click a primer | Select the product with a primer on the other strand |
| Double-click a primer | Edit it |
| Right-click a primer | Edit, delete, import, hide |
| `Delete` (in the database tab) | Delete the selected primers |


---

<a id="aa-s7"></a>

## 7. Assembly and restriction

Assembly and Recombineering have no shortcut; Restriction Digest has none either.

| Keys | Does |
|---|---|
| Drag a fragment box | Reorder |
| Double-click a fragment box | Reverse complement |
| Click a junction pill | Details of that junction |
| Click a fragment row (Digest) | Select it on the sequence |
| Click the ladder lane | Choose another ladder |

<a id="aa-s8"></a>

## 8. Cas9 guides

The Spacer Finder has no keyboard shortcut.

| Keys | Does |
|---|---|
| `Enter` (in the tool) | Find guides |
| Click a row | Select the site and show the cut |
| `Ctrl`/`Shift`+click rows | Select several guides to add |
| Right-click a row | Add as feature, filter values |


---

<a id="aa-s9"></a>

## 9. The Alignment view

| Keys | Does |
|---|---|
| `Ctrl+Shift+G` | Show / hide the Alignment view |
| `Ctrl+Shift+B` | Local Align |
| Wheel | Scroll the tracks |
| `Ctrl` + wheel | Zoom at the pointer |
| `Shift` + wheel | Pan |
| Drag | Pan |
| `Shift` + drag | Select bases |
| Double-click | Zoom in |
| Click the overview | Jump there |
| Click a read, variant, hit | Select it and show its details |
| Drag the line under a track | Resize the track |
| Locus box + `Enter` | Go to `12,000-15,000`, a position or a name |
| `Ctrl`/`Shift`+click (Tracks panel) | Select several tracks |
| `F2` (Tracks, Regions) | Rename |
| Right-click | Track, group, read, variant and region menus |


---

<a id="aa-s10"></a>

## 10. Protein and codons

The Protein view and Detect ORFs have no keyboard shortcuts.

| Keys | Does |
|---|---|
| `Ctrl+Shift+T` | 3-frame translation on the sequence |
| Click a CDS | Show its protein in the Protein view |
| Drag over letters | Select those residues and their codons |
| `Shift`+click (3D view) | Extend the residue selection |
| Right-click a CDS | Copy Translation, Show Translation |


---

<a id="aa-s11"></a>

## 11. Settings

| Keys | Does |
|---|---|
| Click the ⚙ of a pane | Settings, on that view's page |
| Click a group in the page tree | Open or fold it |
| `Esc` | Cancel |


---

<a id="aa-s12"></a>

## 12. The commands at a glance

| You want to | Run |
|---|---|
| See what is in a file | `inspect FILE.gb` |
| Get exact bases | `region FILE.gb 880 20`, `feature FILE.gb lacZ` |
| Find a motif or name | `search FILE.gb GGATCC`, `search FILE.gb MKKL --protein` |
| Cut sites, a digest | `sites FILE.gb --digest EcoRI,HindIII` |
| Guides | `guides FILE.gb --nuclease SpCas9` |
| Align a query | `align FILE.gb QUERY` |
| Reads → changes | `variants FILE.gb READS.bam` |
| Mutate | `kld check|run FILE.gb MUTATIONS.csv` |
| Amplify | `pcr check|run FILE.gb TARGETS.csv` |
| Assemble | `gibson check|run`, `recombineering check|run` |
| Recode a gene | `codon check|run FILE.gb TARGETS.csv` |
| Save as another format | `export FILE.gb fasta OUT.fa` |
| Order primers | `order PRIMERS.csv OUT.csv --scale 25nm --purification STD` |
| Fetch a record | `ncbi get ACCESSION --out OUT.gb` |
| Read the recipes | `skills list`, `skills show index` |

<a id="annex-b"></a>

# Annex B: File formats

<a id="ab-s1"></a>

## 1. Formats

**DNAtelier opens**

- GenBank:
    - `.gb`
    - `.gbk`
    - `.gbff`
    - `.genbank`
- EMBL: `.embl`
- ApE: `.ape`
- SnapGene: `.dna` (read only: DNAtelier never changes a `.dna` file; Save As writes a GenBank copy)
- FASTA (several sequences allowed):
    - `.fa`
    - `.fasta`
    - `.fna`
    - `.fas`
    - `.ffn`
    - `.frn`
    - `.mfa`
- DNAtelier Project:
    - `.dnatelier`
    - `.odp`

**DNAtelier saves**

- GenBank (`.gb`): File > Save, File > Save As…
- DNAtelier Project (`.dnatelier`): File > Save as Project… A project is the GenBank file *plus* the tracks, their order and looks, the highlights, the display switches and the tabs, so it reopens exactly as you left it.

**Other things you import** (not as the main sequence): tracks ([chapter 8](#chapter-8)), primer lists ([chapter 10](#chapter-10)), protein FASTA ([chapter 11](#chapter-11)).

### Files with several sequences

A multi-FASTA file or a GenBank file with several records opens with **one sequence at a time**.

- The **Map** (12 in [chapter 1](#chapter-1)) lists all the sequences; a click on one opens it.
- Edits to a sequence you leave are kept in memory, with their undo, until you close the file; closing asks whether to save them.
- **Import > DNA > Sequence File as New Chromosome…** adds the sequences of another file to the open file, as new records.

### Big files

- A genome of gigabytes opens in the background behind a "Loading…" window.
- If part of a file cannot be read, a **Part of the file was not read** message lists what was skipped. The rest is opened.

<a id="annex-c"></a>

# Annex C: The command line, in full

<a id="ac-s1"></a>

## 1. The batch commands

Pattern for all five: **look → build the CSV → `check` → show the settings → `run`.** A row's `id` names its output; outputs go in a new folder (`--out`); `check` writes nothing.

| Command | Columns of the table | Where its options are |
|---|---|---|
| `kld` | `id,mutation` (HGVS, [section 4](#ac-s4)) | [chapter 13, section 5](#c13-s5) |
| `pcr` | `id,target` | [chapter 12, section 3](#c12-s3) |
| `recombineering` | `id,region,cassette[,orientation]` | [chapter 13, section 5](#c13-s5) |
| `gibson` | `id,source[,region,orientation]`, in joining order | [chapter 13, section 5](#c13-s5) |
| `codon` | `id,feature` | [chapter 17, section 4](#c17-s4) |

Two points that apply to all: a mutation always carries what it expects to find (the reference base or amino acid), as a guard against a wrong coordinate; and a setting the user did not choose stays at its default, so when a result is poor, say so and *offer* a change (a wider `pcr --window`, for instance) instead of making it.

<a id="ac-s2"></a>

## 2. The read-only analyses

- Documented with their chapters: `sites` ([chapter 13, section 5](#c13-s5)), `guides` ([chapter 15](#chapter-15)), `search` ([chapter 4](#chapter-4)), `align`, `msa`, `repeats`, `variants` ([chapter 8, section 10](#c8-s10)), `annotate` ([chapter 9, section 8](#c9-s8)), `synthesis` ([chapter 13, section 5](#c13-s5)).
- **`checkup PLASMID.gb [--min-promoter N] [--min-stem N] [--rbs-reach N] [--no-predict] [--no-library]`**: the Plasmid Checkup of [chapter 9](#chapter-9); each flag is the setting of [chapter 5, section 4](#c5-s4), for that run.

<a id="ac-s3"></a>

## 3. Files, records and the network

- **`inspect`, `feature`, `region`**: [chapter 9, section 8](#c9-s8).
- **`export FILE FORMAT NEW_FILE`**: `genbank` (a .dna file's primers kept as `primer_bind` features), `fasta` (`[topology=circular]` in the header for a circle), `gff3`, `bed` (0-based starts), `tbl`, `proteins` (final stop removed, each CDS's own table). The new file must not exist.
- **`order`**: [chapter 12, section 3](#c12-s3). Ask the user for the scale and purification; do not assume.
- **Files of several records**: write **`FILE#NAME`** wherever a command takes a file (`inspect "genome.gb#NC_002506"`). A bare name is refused with the list of names (`inspect` alone answers every record). `msa` takes such a file whole. **`split FILE [--out NEW_FOLDER]`** writes one file per record; **`merge A B … --out NEW_FILE [--names X,Y,Z]`** joins. Never cut a file by hand with `sed`.
- **`ncbi search WORDS [--db nuccore|protein] [--limit N]`** and **`ncbi get ACCESSION --out NEW_FILE [--db …] [--allow-large]`**. Tell the user which words `ncbi` sends before the first call (what leaves the computer, and the size limits: [chapter 20, section 1](#c20-s1)). A gene name often lists whole genomes first, so show the list and ask which record. `--allow-large` is needed over 20 million bases: ask first.
- **`hub list|get SOURCE`**: [chapter 8, section 10](#c8-s10). `hub list` first says how many files; `hub get` downloads a remote hub's files.
- **`wsltools status`** and **`wsltools install [--only plannotate|terminal]`**: `install` downloads several hundred MB into the user's WSL home and never installs WSL itself. **Only when the user asks.**
- Commands that use the network: `ncbi`, `hub get`, `wsltools install`. Nothing else does.

<a id="ac-s4"></a>

## 4. Positions and mutations

- Positions are **1-based and inclusive** (GenBank and HGVS style).
- **Circular plasmids are read as circles**: sites, guides, repeats, searches (protein too), alignments and parts are found through the origin. A region through the origin is written `START > END` (`region f.gb 880 20`, a `pcr` target `880..39`, a `--region`). A feature that crosses it is used as it is. `inspect` marks it `crosses_origin: true`, with `end` below `start`.
- **Mutations are HGVS**, with the feature name where HGVS writes a reference ID:

| Type | In a feature (`c.`) | On the plasmid (`o.`, `g.` also accepted) | Protein (`p.`) |
|---|---|---|---|
| Substitution | `lacZ:c.360G>C` | `o.1234G>C` | `lacZ:p.Asp120Ala` or `lacZ:D120A` |
| Deletion | `lacZ:c.360_365del` | `o.1234_1240del` | `lacZ:p.Lys12_Gly14del` |
| Insertion | `lacZ:c.360_361insATG` | `o.1234_1235insATG` | `lacZ:p.Lys12_Gly13insAla` |
| Deletion-insertion | `lacZ:c.360_365delinsATG` | `o.1234_1240delinsATG` | `lacZ:p.Lys12_Gly14delinsAla` |
| Duplication | `lacZ:c.360_365dup` | `o.1234_1240dup` | `lacZ:p.Gly13dup` |

- `c.1` is the **A** of the start codon; `c.-N` is upstream of it. A change through the origin uses `o.` positions, first to last (`o.3779_2del`, `o.3780_1insATG`); the file keeps its origin.

<a id="ac-s5"></a>

## 5. Reading an answer

- **`settings`**: each value with its source, `min` and `max` ([chapter 5, section 10](#c5-s10)).
- **`warnings`**: the top-level ones are about settings; each row has its own. Relay both.
- **Error records**: a row that fails is an error record in the JSON and a line on standard error; the rest are processed. Tell the user which rows failed and why, and offer to fix and re-run only those.
- **`ERROR:` on standard error, exit 1**: for you to fix or pass on in plain words. **Never retry blindly.**
- The commands that find places give **1-based** positions, a strand (1 or −1), and an `end` below `start` for a site through the origin of a circle.

<a id="ac-s6"></a>

## 6. Good to know

- **The recipes are tested**: each `## Example` block in `app/agent/skills/<name>.md` is run by the project's tests, and the tests also check that every command has a recipe and a test. If you rely on a recipe's example, it works.
- **Some Settings pages and messages are named differently** in the windows (for instance *Detect Features* in Settings and *Detect Common Features* in the window).
- **Not on the command line**: the Alignment view itself (use `print`), reading the Protein view, or any editing of a sequence by hand: the tools that change a file write a **new** one.
- **When something is not covered**, say so: do not invent a flag. `DNAtelier-cli <command> --help` lists the flags of a command.

---

<a id="annex-d"></a>

# Annex D: Every setting

Every choice the Settings window holds, page by page, as **Tools > Settings…** lists them. A page with no
settings of its own says so, and names the page its values come from. The chapter on
[settings](#chapter-5) explains the pages you are most likely to change.

Two boxes are not rows in a table, so they are not listed here: the **codon usage table**
([the Protein view](#c11-s4)) and the **Features Database sources**
([Detect Features](#chapter-18)). A value given on the command line is for that run only and is never saved.

### Views

**Alignment**

| Setting | Default | Range or choices |
|---|---|---|
| Colour reads by | `Pair orientation & insert size` | Pair orientation & insert size, Strand, None |
| Expected insert size from the reads | `on` |  |
| …otherwise smaller than expected below | `50` | 0 to 100000 |
| …and larger than expected above | `1000` | 0 to 1000000 |
| Show reads when zoomed under | `30000` | 1000 to 1000000 |
| Colour coverage where reads differ from the reference above | `20` | 1 to 100 |
| Show clipped read ends | `on` |  |
| Flag as consensus change (SNP / indel) above | `80` | 1 to 100 |
| Minimum depth to flag | `5` | 1 to 10000 |
| Minimum base quality counted | `13` | 0 to 60 |
| Minimum mapping quality counted | `0` | 0 to 60 |

**Map** — no options of its own; it leads to **Display**.

**Protein** — no options of its own; it leads to **Genetic code**.

**Sequence** — no options of its own; it leads to **Display**.


### Annotations

**Features** — no options of its own.

**Primers**

| Setting | Default | Range or choices |
|---|---|---|
| Na⁺/K⁺ (mM) | `50.0` | 1.0 to 2000 |
| Mg²⁺ (mM) | `1.5` | 0.0 to 100 |
| dNTPs (mM) | `0.6` | 0.0 to 100 |
| Primer (nM) | `50.0` | 1.0 to 100000 |
| 3′ bases compared | `15` | 8 to 30 |
| Of which exact at the 3′ end | `3` | 1 to 30 |
| Mismatches allowed | `2` | 0 to 29 |
| Minimum Tm of a site | `40.0` | 0.0 to 100.0 |
| Show only the best binding site by default | `off` |  |
| Primers list: a primer's sites along the sequence (else the best first) | `off` |  |
| 3′ check: bases | `12` | 6 to 20 |
| 3′ check: mismatches | `0` | 0 to 3 |
| Also check a genome | `on` |  |
| Genome file | `` |  |
| Tm ✓ from | `52.0` | 30 to 90 |
| Tm ✓ up to | `65.0` | 30 to 90 |
| Tm ? within this much outside (else ✗) | `7.0` | 0 to 30 |
| Designed primers: Tm within this much of the target | `5.0` | 0.5 to 30 |
| GC ✓ from | `40` | 0 to 100 |
| GC ✓ up to | `60` | 0 to 100 |
| GC ? within this much outside (else ✗) | `10` | 0 to 50 |
| 3′ clamp ✓: at least … G/C in the last 5 bases | `1` | 0 to 5 |
| 3′ clamp ✓: at most … G/C in the last 5 bases | `3` | 0 to 5 |
| Run ✓: at most … identical bases in a row | `4` | 1 to 20 |
| Hairpin ?: 3′ end below | `-2.0` | -20 to 0 |
| Hairpin ?: anywhere below | `-3.0` | -20 to 0 |
| Hairpin ✗ below | `-6.0` | -20 to 0 |
| Dimer ?: 3′ end below | `-5.0` | -20 to 0 |
| Dimer ?: anywhere below | `-9.0` | -30 to 0 |
| Dimer ✗: 3′ end below | `-8.0` | -20 to 0 |
| Dimer ✗: anywhere below | `-12.0` | -30 to 0 |

**Detect Features**

| Setting | Default | Range or choices |
|---|---|---|
| Minimum DNA identity | `95` | 70 to 100 |
| Minimum protein identity (CDS) | `90` | 50 to 100 |
| Ignore parts shorter than | `15` | 6 to 100 |
| Also search with pLannotate (when installed) | `on` |  |

**Detect ORFs** — no options of its own; it leads to **Genetic code**.


### Tools

**Assembly** — no options of its own.

**Digest** — no options of its own.

**Local Align**

| Setting | Default | Range or choices |
|---|---|---|
| Time limit for one search (0 = none) | `0.0` | 0.0 to 3600.0 |

**PCR** — no options of its own.

**Plasmid Checkup**

| Setting | Default | Range or choices |
|---|---|---|
| Predict promoters, terminators and RBS from motifs | `on` |  |
| Use library parts (Detect Features) | `on` |  |
| Predicted promoter: minimum score | `10` | 8 to 13 |
| Predicted terminator: minimum stem score | `18` | 12 to 40 |
| RBS within | `20` | 5 to 50 |
| Predict only in sequences up to | `300` | 10 to 10000 |

**Recombineering** — no options of its own.

**Spacer Finder** — no options of its own; it leads to **Primers**.

**Synthesis** — no options of its own.

**Terminal** — no options of its own.


### General

**Interface**

| Setting | Default | Range or choices |
|---|---|---|
| Show the start page at every startup | `off` |  |
| Theme | `system` | System, Light, Dark |
| Open files | `tabs` | In tabs, In a side panel, In windows of their own |

**Sequence list**

| Setting | Default | Range or choices |
|---|---|---|
| Placed chromosome name pattern | `^(chr)?(\d+\|X\|Y\|M\|MT)$` |  |
| Collapse the other sequences above | `30` | 2 to 10000 |
| Order of the list | `file` | File order, Natural (chr2 before chr10), Size, largest first |

**Genetic code**

| Setting | Default | Range or choices |
|---|---|---|
| Genetic code | `1 – Standard` | 27 tables, NCBI's plus Syn61 and Syn57 (see [the Protein view](#c11-s4)) |
| Allow alternative start codons | `off` |  |
| Show the genetic code in the toolbar | `on` |  |
| Keep /translation up to date | `on` |  |

**Display**

| Setting | Default | Range or choices |
|---|---|---|
| Show a feature's name after hovering it for | `0.3` | 0.1 to 2.0 |

**Colors** — one standard colour per annotation type: **Change…** picks it, **Reset** puts it back. *Recolor Annotations by Type* paints the open file with them.

**History** — no options of its own.

**Updates**

| Setting | Default | Range or choices |
|---|---|---|
| Look for a new version when DNAtelier starts (once a day), and send one anonymous count | `on` |  |

**Performance**

| Setting | Default | Range or choices |
|---|---|---|
| CPU cores DNAtelier may use | one less than this computer has, at most 8 | 1 to the cores this computer has |

---

<a id="annex-e"></a>

# Annex E: Glossary

Words this guide uses in a particular way. The biology is not explained here, only what the word means
inside DNAtelier.

| Word | What it means here |
|---|---|
| **Annotation** | A feature drawn on the sequence. The Display switches call features *annotations*. |
| **Background genome** | A genome your primers and guides are checked against, to find the other places they would bind. A file opens with none. |
| **Between-bases site** | A feature with no width, written `340^341`: an insertion point, a cut site. |
| **Binding site** | A place a primer anneals well enough to be drawn, by the rules of Settings > Primers > Primer binding. |
| **CDS** | A coding sequence: the feature that carries a protein. DNAtelier keeps its `/translation` in step with the bases. |
| **Display switches** | The five buttons that show or hide annotations, primers, restriction sites, CDS translations and transcription units in every view at once. |
| **Feature** | A named stretch of the sequence with a type and a strand: a gene, a promoter, a tag. |
| **Fragment** | One piece going into an assembly: a file, a region of one, or the selection. |
| **Junction** | Where two fragments meet in an assembly, and what they share there. |
| **Lane** | A ring of the map, or a row of the sequence view, that a feature is moved to when it does not fit beside its neighbours. |
| **Mark** | The verdict a check gives a primer, a guide or a junction: ✓ good, ? worth a look, ✗ bad. |
| **Origin** | Base 1 of a circular sequence. Moving it renumbers everything; a region may run through it (START > END). |
| **Pane** | One rectangle of the window. Any view or tool can go in any pane, even twice. |
| **Part** | An entry of the Features Database: a known promoter, terminator, origin, tag or resistance gene. |
| **Project (`.dnatelier`)** | A file that keeps what a GenBank file cannot: tracks, hidden primers and sites, display switches, the layout. |
| **Recipe** | A Markdown page in `app/agent/skills/` telling an agent how to run one command. |
| **Score** | One number for a primer: how far each check falls outside its band, plus a penalty for each ✗. Lower is better. |
| **Selection** | The stretch of bases every view shares. Picking it in one view picks it in all of them. |
| **Track** | A row of the Alignment view fed by a file: reads, coverage, variants, annotations, a signal. |
| **Transcription unit** | A promoter, what it transcribes and the terminator that stops it, as Plasmid Checkup traces them. |
| **View** | What a pane shows: Sequence, Map, Alignment, Features, Primers, Protein, or a tool. |
| **WIP** | A badge on a part of the program still being finished. Its answers may change. |

---

<a id="annex-f"></a>

# Annex F: Every menu item

The menu bar as it stands, item by item. Where a function lives in the guide is said in the chapter that owns it; this is only the map.

Every function of the program is in one of ten menus. `F1` lists all the keys.

- **File**:
    - New…
    - Open…
    - Open Recent
    - Save
    - Save As…
    - Save as Project (.dnatelier)…
    - Remove Tracks…
    - Close Tab
    - Close Window
    - Quit
- **Edit**:
    - Undo
    - Redo
    - Cut
    - Copy
    - Paste
    - Select All
    - Copy Reverse Complement
    - Circular Sequence
    - Set Origin to Selection Start
- **View**:
    - Complementary Strand
    - Display Filter (side panel), History (side panel) and Files (side panel)
    - Hide Gene Arrow when its CDS is Alone
    - Theme:
        - System
        - Light
        - Dark
    - Reset View Tabs
    - Open Files:
        - In Tabs
        - In a Side Panel
        - In Windows of Their Own
- **Import**:
    - DNA:
        - Sequence File (GenBank, .dna, FASTA, Project)
        - Sequence File as New Chromosome
        - From NCBI (Nucleotide)
        - Background Genome from NCBI
    - Tracks:
        - Track File (GFF, GTF, BED, bigWig, bedGraph, VCF, BAM)
        - Track Hub (UCSC)
    - Proteins (work in progress):
        - Protein FASTA (3D structure)
        - From NCBI (Protein)
    - Primers:
        - Primer List (TSV, CSV, FASTA)
- **Export**:
    - Whole File:
        - GenBank (.gb)
        - DNAtelier Project (.dnatelier: Tracks, Alignments, Display)
        - NCBI Submission (.fsa + .tbl for table2asn)
    - DNA:
        - FASTA
        - FASTA of the Selection
        - Plain Text (bases only)
    - Features:
        - GFF3
        - BED
        - NCBI Feature Table (.tbl)
    - Protein:
        - CDS Translations (FASTA)
        - Translation of the Selection (FASTA)
    - Alignments (SAM): one entry per loaded BAM
    - Primers:
        - Primer Database (TSV, CSV, FASTA)
        - For Ordering (IDT plate, CSV)
    - Image of the Current Tab (SVG, PNG, TIFF)
- **Feature**:
    - New Feature from Selection
    - Detect Common Features
    - Recolor Annotations by Type
    - Keep /translation up to Date
    - Update /translation Now
- **Primers**:
    - New Primer…
    - New Primer (Forward) from Selection
    - New Primer (Reverse) from Selection
    - Primer Database…
    - Options…
- **Databases**:
    - Features Database…
    - Primer Database…
- **Tools**:
    - Assembly:
        - Gibson / HiFi
        - Golden Gate
        - Restriction / ligation
        - KLD
    - Recombineering
    - Align Clipboard
    - Recode CDS…
    - Settings…

    The other tools — Spacer Finder, Local Align, Restriction Digest, Detect ORFs,
    Plasmid Checkup, Terminal — are not in this menu: they open as a **pane**, from a pane's view picker
    (area 10). Local Align keeps a key of its own, `Ctrl+Shift+B`. Detect Common Features is in the **Feature** menu
    (`Ctrl+Shift+A`) as well.
- **Help**:
    - Keyboard Shortcuts
    - Citations
    - About and Licence
    - Tutorial
    - Welcome
    - Website
    - Report a Problem
    - Request a Feature
    - Troubleshooting:
        - Open Log Folder
        - Copy Diagnostics
        - Self-Test
        - Performance Timings
    - Check for Updates
    - File Associations
    - Run Setup Again
