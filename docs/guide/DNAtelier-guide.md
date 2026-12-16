# DNAtelier guide

> Written from the running program and its source. **New here? Start with the [tutorial](#chapter-0)**, 25 minutes.
> Then four parts: the principles that hold everywhere, then each view, then each tool, then the annexes to look things up in.
> **Reading this as an agent?** Everything the window does can also be done with no window through
> `DNAtelier-cli`. Every chapter ends with *From the command line*, and
> [the command-line chapter](#chapter-21) is the map. See also
> [Using DNAtelier through an AI agent](../AGENT_GUIDE.md).

## Contents

**Part 0 — Start here**

- **[0. Tutorial: repair a broken clone](#chapter-0)**
    - [1. Open the plasmid](#c0-s1)
    - [2. Load the reads and find what differs](#c0-s2)
    - [3. Name the missing piece](#c0-s3)
    - [4. Edit a copy to match the clone](#c0-s4)
    - [5. Repair the clone by KLD](#c0-s5)
    - [6. Let an agent do the next job](#c0-s6)
    - [7. Where next](#c0-s7)

**Part 1 — General principles**

- **[1. The main window](#chapter-1)**
    - [1. The window at a glance](#c1-s1)
- **[2. Opening, creating and saving files](#chapter-2)**
    - [1. The Welcome page](#c2-s1)
    - [2. Open a file](#c2-s2)
    - [3. Never lose your work](#c2-s3)
    - [4. Save, and export a copy](#c2-s4)
- **[3. Editing and History](#chapter-3)**
    - [1. The window while you edit](#c3-s1)
    - [2. Change the bases](#c3-s2)
    - [3. Circular or linear, and the origin](#c3-s3)
    - [4. 🔒 The DNA lock](#c3-s4)
    - [5. Undo, redo and the History](#c3-s5)
- **[4. Search](#chapter-4)**
    - [1. The search bar](#c4-s1)
    - [2. What you can look for](#c4-s2)
    - [3. The options](#c4-s3)
    - [4. Reading the result](#c4-s4)
    - [5. Big sequences and whole files](#c4-s5)
    - [6. Other ways to find something](#c4-s6)
- **[5. Settings, and where things are kept](#chapter-5)**
    - [1. Where it is stored](#c5-s1)
    - [2. The Help menu](#c5-s2)

**Part 2 — View by view**

- **[6. The Sequence view](#chapter-6)**
    - [1. Place the cursor and select](#c6-s1)
    - [2. The menus of the sequence view](#c6-s2)
    - [3. Translation on the sequence](#c6-s3)
- **[7. The Map view](#chapter-7)**
    - [1. What the map shows](#c7-s1)
    - [2. Moving around and clicking](#c7-s2)
    - [3. A file with several chromosomes](#c7-s3)
- **[8. The Alignment view](#chapter-8)**
    - [1. What this chapter covers](#c8-s1)
    - [2. Opening the Alignment view](#c8-s2)
    - [3. Moving around](#c8-s3)
    - [4. The rows that are always there](#c8-s4)
    - [5. Reads (BAM files)](#c8-s5)
    - [6. Other tracks](#c8-s6)
    - [7. The Tracks panel and track menus](#c8-s7)
    - [8. Regions, recap and images](#c8-s8)
- **[9. The Features view](#chapter-9)**
    - [1. What a feature is](#c9-s1)
    - [2. Make a feature](#c9-s2)
    - [3. Edit, hide and delete a feature](#c9-s3)
    - [4. The Features view](#c9-s4)
    - [5. The Features Database](#c9-s5)
    - [6. Keeping the protein in step](#c9-s6)
    - [7. Exporting features](#c9-s7)
- **[10. The Primers view](#chapter-10)**
    - [1. Primers in DNAtelier](#c10-s1)
    - [2. Make a primer](#c10-s2)
    - [3. The Primers view](#c10-s3)
    - [4. When a primer is said to bind](#c10-s4)
    - [5. The Primer Database](#c10-s5)
    - [6. Is the primer specific? The background genome](#c10-s6)
- **[11. The Protein view](#chapter-11)**
    - [1. What this chapter covers](#c11-s1)
    - [2. The Protein view](#c11-s2)
    - [3. 3D structure, UniProt and domains](#c11-s3)
    - [4. The genetic code](#c11-s4)
    - [5. Keeping `/translation` in step](#c11-s5)

**Part 3 — The tools**

- **[12. Design primers, and PCR](#chapter-12)**
    - [1. Design primers for a region](#c12-s1)
    - [2. Order primers](#c12-s2)
- **[13. Assembly](#chapter-13)**
    - [1. What is here](#c13-s1)
    - [2. The Assembly tab](#c13-s2)
    - [3. The methods](#c13-s3)
- **[14. Restriction sites and digests](#chapter-14)**
    - [1. Restriction sites](#c14-s1)
    - [2. Restriction Digest](#c14-s2)
- **[15. Cas9 and Cas12a guides](#chapter-15)**
    - [1. What the Spacer Finder does](#c15-s1)
    - [2. The nucleases](#c15-s2)
    - [3. Where it looks](#c15-s3)
    - [4. The guides table](#c15-s4)
    - [5. Checking specificity](#c15-s5)
    - [6. Use a guide](#c15-s6)
- **[16. Local Align and multiple alignment](#chapter-16)**
    - [1. Local Align](#c16-s1)
    - [2. Multiple alignment](#c16-s2)
- **[17. ORFs, recoding and codon usage](#chapter-17)**
    - [1. Detect ORFs](#c17-s1)
    - [2. Recode a gene, or move it to another genetic code](#c17-s2)
- **[18. Detect Features and Plasmid Checkup](#chapter-18)**
    - [1. Find the features a file lacks](#c18-s1)
    - [2. Plasmid Checkup](#c18-s2)
- **[19. Synthesis](#chapter-19)**
    - [1. Test Synthesis](#c19-s1)
- **[20. NCBI, the Terminal and mapping reads](#chapter-20)**
    - [1. Import from NCBI](#c20-s1)
    - [2. The Terminal](#c20-s2)
- **[21. The command line and agents](#chapter-21)**
    - [1. What it is](#c21-s1)
    - [2. The rules, in short](#c21-s2)
    - [3. The commands](#c21-s3)

**Annexes**

- **[Annex A: Every shortcut](#annex-a)**
    - [1. Main window](#aa-s1)
    - [2. Opening and saving](#aa-s2)
    - [3. Editing](#aa-s3)
    - [4. Search](#aa-s4)
    - [5. Features](#aa-s5)
    - [6. Primers](#aa-s6)
    - [7. Assembly and restriction](#aa-s7)
    - [8. Cas9 guides](#aa-s8)
    - [9. The Alignment view](#aa-s9)
    - [10. Protein and codons](#aa-s10)
    - [11. Settings](#aa-s11)
    - [12. The commands at a glance](#aa-s12)
- **[Annex B: File formats](#annex-b)**
    - [1. Formats](#ab-s1)
- **[Annex C: The command line, in full](#annex-c)**
    - [1. The batch commands](#ac-s1)
    - [2. The read-only analyses](#ac-s2)
    - [3. Files, records and the network](#ac-s3)
    - [4. Positions and mutations](#ac-s4)
    - [5. Reading an answer](#ac-s5)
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

**What you need.** DNAtelier, and these files in its `demo` folder: `tutorial_plasmid.gb` (the design), `tutorial_reads.bam` (reads of the clone, mapped to the design, with its index beside it) and `tutorial_clone.gb` (the clone as sequenced, a checkpoint you can open if you get lost in step 4). **Help > Tutorial** opens this chapter and the plasmid, as a new unsaved file, so the program's own copy is never overwritten.

Commands in grey boxes run on the command line, from a folder you can write to that holds a copy of `demo` (the installed one may be read-only). They are the same functions as the windows (see [chapter 21](#chapter-21)); the tutorial runs without them, and you can skip them.

<a id="c0-s1"></a>

## 1. Open the plasmid

**Help > Tutorial** does this for you, or choose **File > Open…** and `demo/tutorial_plasmid.gb`: both are in the **menu bar** (1).

![The tutorial plasmid in the default layout, numbered: menu bar (1), view tabs (2), Sequence (3), Map (4), Features (5), a pane's view picker (6), Circular (7), DNA lock (8), length (9), file tabs (10)](images/tutorial_open.png)

- The file opens in a **file tab** (10), beside any file already open (here `pBAD30_eilR.gb`). Its **view tabs** (2) hold panes: the *Sequence* (3) on the left, the *Map* (4) and the *Features* (5) on the right ([chapter 1](#chapter-1)).
- Click a feature in the Map (4): the Sequence view scrolls to it and selects its bases. The three views share one selection ([chapter 1, section 1](#c1-s1)).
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

**Optional: ask the Plasmid Checkup.** In a pane's view picker choose **Plasmid Checkup**: it opens in a tab of its own, taking 60 % of the width beside the map and the sequence, and nothing runs yet. Press **Run Checkup**. Phase 1 (*Annotate*) lists the same parts as Detect Features, with the araBAD and Pc promoters ticked. **Untick `araBAD promoter`** and press **Apply Ticked and Continue**, then again under phase 2 (*Find Elements*): the verdicts say `eilR` is *Not expressed* (no promoter reaches it), the same fact as the missing piece, while `araC` is *Expressed*. Press **Run Checkup** again and leave every row ticked: `eilR` is *Expressed*. Your file was never changed (the map and the sequence only drew the temporary copy); **Add to Document** would write what you accepted in one step of Undo ([chapter 18](#c18-s2)).

From the command line (the defaults of every phase are accepted, nothing is written; `phases` lists what each phase proposed):

```console
DNAtelier-cli checkup demo/tutorial_plasmid.gb --no-plannotate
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

Every pane shows the *same* open file, so a click in one is seen in the others at once: select a gene in the Features table (13) and it is selected on the map (12) and in the sequence (11).

### 1 · Menu bar

Every function of the program is in one of ten menus: **File**, **Import**, **Export**, **Edit**, **View**,
**Feature**, **Primers**, **Databases**, **Tools** and **Help**. [Annex F](#annex-f) lists every item of every
one of them; the chapter that owns a function explains it. `F1` lists all the keys.

Two things the menus do *not* hold. The tools that open as a pane — Spacer Finder, Local Align, Digest, Detect
Features, Detect ORFs, Plasmid Checkup, Terminal — are picked in a pane's view picker (area 10), not from
**Tools**; the Plasmid Checkup opens in a tab of its own, with the Map and the Sequence beside it (60 | 40), when picked there (the picker marks such entries with the new-tab icon). And a few actions have a key but no menu entry at all; they are in [Annex A](#annex-a).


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
- With two or more files open, a row of **file tabs** appears above these.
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
    - Each line: the name (● while it has unsaved changes), its size and folder. A click shows the file; right-click has the file tab's menu. A filter box and **Sort** (*Tab order* or *Folder*) are above the list.

### 9 · Display switches

Five buttons that show or hide one kind of thing in every view at once:

- ![Annotations switch](images/switch_annotations.png) annotations (features)
- ![Primers switch](images/switch_primers.png) primers
- ![Restriction sites switch](images/switch_enzymes.png) restriction sites (hidden by default)
- ![CDS translations switch](images/switch_cds.png) CDS translations (the amino acids under the bases)
- ![Transcription units switch](images/switch_units.png) transcription units

Click to toggle; right-click for the full display filter.

### 10 · Pane header

Each pane has one.

- **Name ▾** picks what the pane shows:
    - a *view*: Sequence, Map, Alignment, Protein
    - an *annotation list*: Features, Primers, Detect Features, Detect ORFs
    - a *tool*: PCR, Spacer Finder, Local Align, Digest, Terminal
    - Assembly, Recombineering, Synthesis and Plasmid Checkup open in a tab of their own instead: their entry in the picker carries a small arrow-out-of-a-square mark (tooltip *Opens in its own tab*). Choosing one shows the tab that already holds it, or opens a new one, and the pane you chose it in keeps what it shows (the same from the menus and keys).
- **⚙** opens the options of this view (the same as Tools > Settings > the view's page).
- **?** shows a quick guide to this view, with a button that opens this guide at its chapter.
- **◫** splits the pane to the right, **⬓** splits it below, **✕** closes it.
- Any other tool can go in any pane, even twice.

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

- At the left: messages ("Saved", "7 primers added…").
- At the right: where the cursor is (or the size of the selection) and the length of the sequence, and before them one **pill** for each process running in the background ([chapter 11, section 3](#c11-bg)). The grey tip at the left gives way while a pill shows.

<a id="c1-s3"></a>

## 3. Good to know

- **Everything is undoable** ([chapter 3, section 5](#c3-s5)). Autosave keeps a recovery copy if the program stops ([chapter 2, section 3](#c2-s3)).
- **The layout is yours to change.** Split a pane (10), pick another view in it, or add a tab (5). View > Reset View Tabs brings the default back. Only a `.dnatelier` project saves your layout and tracks with the file.
- **Nothing leaves your computer** unless you use a feature that needs the network: NCBI import, structure download (the protein sequence goes to the PDB and ESMFold, only an accession to AlphaFold DB), UniProt match (only a checksum of the protein), Find Similar Proteins (the protein sequence itself and an email address go to EMBL-EBI's BLAST service), Domains (only a UniProt accession, or that checksum), update check (which also sends one anonymous count: the version number only). Nothing is sent before you press the button, and no question comes first: each says what it sends ([chapter 11, section 3](#c11-s3)).
- **Every table works the same way.** Click a column title to sort. Right-click a title to keep only some of its values, and a cell for *Show only X = V* / *Hide X = V* / *Show All Rows*. Right-click anywhere in a result table for **Copy Rows** (tab-separated, ready for a spreadsheet).

<a id="chapter-2"></a>

# Chapter 2: Opening, creating and saving files

<a id="c2-s1"></a>

## 1. The Welcome page

A page that opens over the window when the program starts.

![The Welcome page with 3 numbered areas](images/welcome_annotated.png)

**When it appears**

- At the first start of each day.
- At every start, if you tick **Show at every startup**.
- Any time, from Help > Welcome.

- **1 · What is new.** The changelog of the version you run. **Full changelog…** opens every version.
- **2 · Recent files.** The last twelve files, pinned ones first, in bold.
    - Click a file to open it (the page closes).
    - Right-click for **Pin to the Top** / **Unpin**, or **Remove from the List**.
- **3 · Open the Demo Plasmid.** `pBAD30_eilR.gb`, a 5,936 bp plasmid, as a new *unsaved* file. Save asks where to write it, so the bundled copy is never overwritten.

<a id="c2-s2"></a>

## 2. Open a file

- **File > Open…** (`Ctrl+O`), then pick a file.
- **File > Open Recent**, the same list as the Welcome page.
- **Drag and drop** one or several files onto the window.
- **Double-click** the file in your file explorer, once DNAtelier is set to open sequence files (Help > File Associations). If DNAtelier is already running, the file opens in it as a new tab.
- **The command line**: `DNAtelier file1.gb file2.fa`.
- **Import > DNA > Sequence File…** also opens a file.

Where the file opens:

- In the window if it is empty.
- Otherwise as a **new file tab** of the window (the default), listed in the window's **Files** side panel with View > Open Files > In a Side Panel, or in a **window of its own** with View > Open Files > In Windows of Their Own.

<a id="c2-s3"></a>

## 3. Never lose your work

- **Unsaved changes.** Closing a file (or the program) with unsaved changes asks **Save / Discard / Cancel**.
- **Autosave.** Every minute DNAtelier writes a recovery copy of a file with changes. It never touches your file; only Save does.
- **Recovery.** If the program stopped, the next time you open that file it asks **Recover Changes** or **Discard Changes**.

<a id="c2-s4"></a>

## 4. Save, and export a copy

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

**Image of the Current Tab** asks for the format, the resolution and a size, and offers **Light background**, which draws white paper and dark text even when the program is dark. It is not the Alignment view's *Export This Region as Image…* ([the Alignment view](#c8-s8)).

<a id="c2-s5"></a>

## 5. From the command line

- `DNAtelier-cli export FILE FORMAT OUT`: `genbank`, `fasta`, `gff3`, `bed`, `tbl` or `proteins`. The output file must not exist.
- `DNAtelier-cli split FILE` and `DNAtelier-cli merge A.gb B.gb --out NEW.gb`: a file of several records, taken apart or put together.
- A record of a multi-record file is addressed as `FILE#NAME` everywhere.

<a id="chapter-3"></a>

# Chapter 3: Editing and History

<a id="c3-s1"></a>

## 1. The window while you edit

Every change goes through the **sequence view**; all other views are kept in sync.

![The DNAtelier window after a few edits, with 2 numbered areas](images/editing_annotated.png)

- **1 · The status bar.** Under a selection it shows the first and last base, the length, the GC content and the Tm.
- **2 · The History.** Every change, in plain words ([section 5](#c3-s5)).

<a id="c3-s2"></a>

## 2. Change the bases

Everything below replaces the selection, or works at the cursor if nothing is selected. Each action is **one undo step**.

- **⌨ Type** `A`, `C`, `G`, `T` or `N` (lower case is fine). Any other letter is refused: ambiguity codes (`R`, `Y`…) can only be pasted.
- **⌫ `Backspace`** deletes the selection, or the base before the cursor. **`Delete`** the base after it.
- **✂ Cut** (`Ctrl+X`) copies the selection, then deletes it.
- **📋 Paste** (`Ctrl+V`) puts the clipboard in place of the selection.
    - It accepts bases written with spaces, line breaks, numbers (a GenBank `ORIGIN` block) and a FASTA header line: all removed before pasting.
- **Features come along.** A copy made in DNAtelier carries the features inside it. Pasting it (in this file, another file, another window) adds them. Pasting plain text from another program adds bases only.
- **Copy Reverse Complement** (`Ctrl+Shift+C`) puts the other strand on the clipboard, with its features flipped onto it.
- **Features follow the edit** and move with their bases.

### Edited bases are marked

Until you save, the sequence view shows **what you changed**, so you can check it before it is written.

![The sequence view after inserting GATC and deleting 6 bases, with 2 numbered areas](images/edited_bases_annotated.png)

- **1 · An insertion.** The new bases (`GATC`, and its complement `CTAG` below) are drawn in **blue** with a thin blue underline. Typed, pasted and replacing bases are all marked the same way.
- **2 · A deletion.** Nothing is left to colour, so a small blue **^** sits over the place where bases were removed (here, six bases that were just before it).
- **Replacing** a stretch marks the new bases in blue; the old ones are gone.
- **Save** (or Save As) clears all the marks: from then on the file on disk and the window agree.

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

<a id="c3-s5"></a>

## 5. Undo, redo and the History

- **Edit > Undo** (`Ctrl+Z`) and **Redo** (`Ctrl+Y`) say what they will do: "Undo Inserted 4 bp at 301". There is no limit while the file is open. The title bar shows `*` until you save.
- **View > History** (`Ctrl+H`, or the **⧗ History** button) opens the History panel on the right (area 2 of the picture in [section 1](#c3-s1)). It reads the same undo steps, so it is the Edit > Undo list in full.

To go back:

- Select a row, then press **Go back to before this change** (a double-click does the same). The change and everything after it is undone. On a greyed row the button reads **Redo up to this change**.
- Or drag **▶ Current sequence** up (go back) or down (redo).

Good to know:

- The panel lists the last 300 rows; older steps are still undone by `Ctrl+Z`.
- A file with several records (multi-FASTA, multi-record GenBank) has **one** History for all of them; each row starts with its record's name.

<a id="chapter-4"></a>

# Chapter 4: Search

<a id="c4-s1"></a>

## 1. The search bar

In the toolbar, left of From / To. It is there while a file is open.

![The DNAtelier window after searching for ATGAGT, with 3 numbered areas](images/search_annotated.png)

- **1 · The search box.** Type, and the hits are found as you type. On the right, a counter ("1 of 5").
- **2 · The sequence view.** Every hit is highlighted, the current one is selected. A hit on one strand is marked on that strand only.
- **3 · The status bar.** Says what the current hit is: `ATGAGT  521–526 →`.

<a id="c4-s2"></a>

## 2. What you can look for

- **DNA**: `GAATTC`, `atgagt`, `TTGACA`.
    - Both strands are searched (a hit on the reverse strand shows `←`).
    - Spaces and case are ignored.
    - **IUPAC codes** work: `RGATCY` (R = A or G, Y = C or T, N = any…). A query of IUPAC letters shorter than 5 (`cat`, `SsrA`) is looked up as a **name** instead, so a short word is not taken for DNA.
- **A protein motif**: `HHHHHH`, `MKXXL`. One-letter code, `X` is any amino acid, `*` a stop; at least 3 letters, and the **Translations** option must be on. It is looked up in the 3 frames of both strands, with the genetic code chosen in the toolbar; the hit says its frame (`frame +2`).
- **A name**:
    - **A feature**: `araC`, `terminator`. Its label, gene, product, locus tag, protein id or note contains the text, case ignored. With **Feature details**, any value of any qualifier, and the feature's type.
    - **A primer**: its name finds where it binds (on by default).
    - **An enzyme**: `EcoRI` finds its sites (an isoschizomer's name works too). Needs **Restriction sites** on.
    - **An item of a loaded track** (an annotation track, [chapter 8](#chapter-8)): its name.

A search can have several kinds of hits at once (`araC` finds the gene and the CDS, and the promoter if its name contains it).

<a id="c4-s3"></a>

## 3. The options

Click ⚙. The choices are remembered between sessions, and changing one searches again at once.

![The options of the search bar, with 8 numbered areas](images/search_options_annotated.png)

- **1 · Both strands.** Also finds the reverse complement of DNA. On by default.
- **2 · IUPAC codes.** `R`, `Y`, `S`, `W`, `K`, `M`, `B`, `D`, `H`, `V`, `N` in the query stand for several bases. On by default.
- **3 · Fuzzy: up to** 1 to 10 mismatches. Off by default. Never more than a third of the query's length.
- **4 · Translations.** Looks for a protein motif ([section 2](#c4-s2)).
- **5 · Feature details.** Looks in every qualifier of the features, not only their names.
- **6 · Restriction sites.** An enzyme's name finds its sites.
- **7 · Primers.** A primer's name finds where it binds. On by default.
- **8 · Where**:
    - **This sequence** (default).
    - **Selection only**: hits inside the selected bases.
    - **All sequences in this file**: every record of a multi-FASTA file (DNA only: names and protein motifs belong to the open sequence).

<a id="c4-s4"></a>

## 4. Reading the result

- **The counter** inside the box: `3 of 12` (the 3rd hit is selected), `No hits`, or `20,000+` (the search stops at 20,000 hits: look for something longer or more specific). `Searching…` and `Press Enter`: see [section 5](#c4-s5).
- **Next and previous.** `Enter` or `F3` goes to the next hit, `Shift+Enter` or `Shift+F3` to the previous, and wraps round the end.
- **Going to a hit** selects it and scrolls every view to it (a feature is selected as a feature). A hit in another record of a file opens that record.
- **The status bar** shows the hit: `ATGAGT  521–526 →`, and `in <record>` for a file search.
- **Esc** clears the highlights and puts the cursor back in the sequence view.

<a id="c4-s5"></a>

## 5. Big sequences and whole files

- Up to 2,000,000 bases the search runs by itself as you type. Above that, or with **All sequences in this file**, it waits for `Enter` and runs in the background (typing again or editing stops it).

<a id="c4-s6"></a>

## 6. Other ways to find something

- **A position**: `Ctrl+G`, or the From / To boxes ([chapter 3](#chapter-3)).
- **A feature in the table**: the *Filter features…* box above the Features table narrows the list ([chapter 9](#chapter-9)).
- **Where a sequence is, with gaps and mismatches**: Local Align, `Ctrl+Shift+B` ([chapter 8](#chapter-8)). Its *Folder* scope asks "which of my plasmids carries this sequence?" over every file of a folder.

<a id="c4-s7"></a>

## 7. From the command line

`DNAtelier-cli search FILE QUERY [--fuzzy N] [--single-strand] [--no-iupac] [--protein] [--details] [--enzymes]`

One JSON answer: `hits[]` with `kind`, `label`, `start`, `end` (1-based), `strand`, `mismatches`, and
`feature_index` when the hit is a feature. `--protein` looks for a protein motif in every reading frame;
`--enzymes` includes restriction sites. The search is read-only and changes nothing.

<a id="chapter-5"></a>

# Chapter 5: Settings, and where things are kept

<a id="c5-s1"></a>

## 1. Where it is stored

- **The data folder**: `%APPDATA%\DNAtelier` on Windows (or the folder named by the `DNATELIER_DATA_DIR` variable).
- Three files:
    - **`settings.ini`**: every choice you make, in Settings or in a menu.
    - **`window.ini`**: what the interface remembers (window size, column widths, a dialog's last choices).
    - **`recent.ini`**: recent files, recent background genomes and the Terminal's commands.
- Beside them: `primers.tsv`, `parts.tsv` (your databases, chapters [9](#chapter-9) and [10](#chapter-10)), `enzyme_inventory.json`, `genetic_codes/` and `codon_usage/` (your codes and tables), `autosave/`.
- **The local folder**: `%LOCALAPPDATA%\DNAtelier` on Windows (the same folder as the data folder on macOS and Linux): what is downloaded or belongs to this computer only, so it does not travel with a roaming profile: `genomes/`, `ncbi/`, `structures/`, `update/`, `logs/`, `vendor/`.

<a id="c5-s2"></a>

## 2. The Help menu

- **Keyboard Shortcuts…** (`F1`): a tab for the menus, then one tab for each panel.
- **Citations…**: the articles behind some algorithms used in DNAtelier.
- **About and Licence…**: the version, the Qt version, and the licence (AGPL-3.0).
- **Tutorial**: opens the [tutorial](#chapter-0) in your browser (the guide that came with the program, so it works offline) and the tutorial plasmid as a new unsaved file.
- **Welcome…**: the start page.
- **Website**: opens the DNAtelier website.
- **Report a Problem…** and **Request a Feature…** open a prefilled form in your browser. Nothing is sent until
  you send it, and nothing of your sequences goes into it.
- **Troubleshooting**: **Open Log Folder**, **Copy Diagnostics** (the version, the system and the last lines of the log, no sequences), **Self-Test…** (its **Check Online Certificates** button tries the secure connection to the PDB, AlphaFold DB, UniProt, InterPro and NCBI and says which fail and why; nothing of yours is sent) and **Performance Timings…**.
- **Check for Updates…**: the new version's notes, then **Install and Restart**, **Later**, or **Skip This Version**.
- **File Associations…**: which extensions open in DNAtelier, with **Register**, **Remove Registration** and
  **Open Windows Settings**.
- **Run Setup Again…**: the first-run setup, to install or repair the optional tools.

<a id="c5-s3"></a>

## 3. Good to know

- A change made in Settings applies **after OK**, to every open file; the primer lists are matched again.
- The settings are **not saved in a file or project** (except the genetic code, which a `.dnatelier` project carries).

<a id="c5-s4"></a>

## 4. From the command line

- **There is no `DNAtelier-cli settings` command.** The commands read the saved settings, and each JSON answer has a `settings` block saying where every value came from (`default`, `saved in DNAtelier` or `command line`, with `min` and `max` where the window has them). A batch also writes it to `settings.json` in its output folder.
- **A value given on the command line is for that run only**, never saved. One beyond the window's limits is used as given, with a warning.
- To fix a choice for several runs, change it in Settings. The recipes (`DNAtelier-cli skills show <name>`) say which flag overrides which setting.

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
    - **From** and **To** in the toolbar show the selection (1-based, both ends included, `1,204`). Type in either box and the selection follows as you type.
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

- A **CDS** feature shows its protein under its arrow: one letter per codon, small ticks between codons, **stops as red blocks**. One-letter codes only (the Protein view's **Letters** choice, [chapter 11](#c11-s2), does not apply here).
- **Display panel** switches:
    - **CDS translations** (on by default)
    - **3-frame translation** (off)
- **Right-click a CDS** (Sequence, Map, Alignment view or Features table):
    - **Show in Protein View** (first; one CDS at a time): selects the CDS and switches to the file's first Protein tab, or opens one if it has none ([chapter 11](#c11-s2))
    - **Copy Translation**: the protein **without its final stop**, to the clipboard (`Translation of <label> copied (N aa).`)
    - **Show Translation** (checkable, per CDS; greyed when *CDS translations* is off). With several features selected: `Show Translation (N CDS)`.
- **How a CDS is read**: its own `/transl_table` always wins over the setting; `/codon_start` and simple `/transl_except` (such as selenocysteine) are honoured. When DNAtelier cannot follow an annotation, it draws the CDS plainly and says why in the hover.

<a id="c6-s4"></a>

## 4. From the command line

- `DNAtelier-cli region FILE.gb START END`: the bases you would have selected (1-based and inclusive;
  START > END reads through the origin of a circular plasmid).

<a id="chapter-7"></a>

# Chapter 7: The Map view

<a id="c7-s1"></a>

## 1. What the map shows

The whole sequence at once: a **circle** when the file is circular, a **line** when it is not.

![The Map view of a plasmid](images/map_view.png)

<a id="c7-s2"></a>

## 2. Moving around and clicking

- **Click a feature** to select it everywhere; **double-click** to edit it. **Click the backbone** to put the cursor there, **drag** to select. The Sequence view scrolls to what you picked.
- **Click a primer arrow** to select it.
- **Right-click** a feature for its menu (Edit, Delete, Hide and, for a CDS, Show in Protein View, Copy Translation, Show Translation, Recode CDS…), or a selection for the Sequence view's menu.
- A **circular** map always shows everything. A **linear** one zooms: wheel (around the pointer), `Shift`+wheel or middle-button drag to pan, or the slider at the right edge. This zoom is the map's own.

Nothing on the map changes the bases: to edit, work in the Sequence view.

<a id="c7-s3"></a>

## 3. A file with several chromosomes

A file with more than one record (several chromosomes or replicons, a multi-FASTA, a multi-record GenBank) lists them above the map, one line each with a bar as long as the record.

![The record list of a file of eight records, with 4 numbered areas](images/chromosomes_annotated.png)

- **1 · Filter.** Keeps the records whose name has your text.
- **2 · Sort.** *File order* (default), *Natural* (chr2 before chr10) or *Size*. It never changes the file.
- **3 · A record.** Click it to open it: every view, the search bar and the tools follow. Right-click for Open, Move Up / Down, **Export as GenBank (.gb)…** (that record alone) and **Remove from File…**. Drag a line to reorder the records (in File order, unfiltered); the file is saved in that order.
- **4 · Other sequences.** `chr1`…`chr22`, `chrX`, `chrY`, `chrM` are listed first; unplaced, alt and decoy contigs go under this line. Which names count as placed is a setting (Settings > Sequence list).

From any view, `Alt+Down` / `Alt+Up` open the next / previous record, and `Ctrl+K` (**Go to Sequence…**) opens a filtered list with the sizes. Coming back to a record puts back its selection and the map's zoom.

<a id="chapter-8"></a>

# Chapter 8: The Alignment view

<a id="c8-s1"></a>

## 1. What this chapter covers

- **The Alignment view**: a genome-browser style pane, with the sequence at the top and **tracks** under it: reads, coverage, variants, annotations, signals.
- **Tracks**: files that sit *beside* the sequence (BAM, BED, GFF/GTF, VCF, bigWig, bigBed, bedGraph) and are not part of it.

<a id="c8-s2"></a>

## 2. Opening the Alignment view

- Pane view picker: **Alignment** (Views column). Or **Ctrl+Shift+G** (View > Alignment View, a hidden action).
- It opens by itself when you load a track or when Local Align finds hits.

![The Alignment view with a BAM loaded, 5 numbered areas](images/alignment_view_annotated.png)

- **1 · The toolbar.**
    - ▢ shows or hides the Tracks panel.
    - **Locus box**: type `12,000-15,000` (select and zoom), `12000` (go there) or a name (feature, primer, track item), then `Enter`.
    - **−** / **+**: zoom out / in (×2).
    - **Whole Sequence**, **Selection**: zoom to all, or to the selection.
    - ⠿ thin guide lines under the tracks (on by default).
    - **?** the legend: a drawing and a line for every colour and mark of the view, with the thresholds in use.
- **2 · The overview and the ruler.** Both stay at the top while the tracks scroll.
    - The overview is a bar with a blue window on it: click or drag to jump.
    - The ruler counts in bp, then kb, then Mb. A dashed box on it shows what the Sequence view shows.
- **3 · The built-in rows**, in a group named *Sequence* ([section 4](#c8-s4)).
- **4 · Coverage** of a BAM file, with the peak depth (here `37×`) at the left.
- **5 · Variants**: where the reads differ from your sequence ([section 5](#c8-s5)).

<a id="c8-s3"></a>

## 3. Moving around

- **Scroll wheel**: scrolls the tracks up and down.
- **`Ctrl` + wheel**: zoom at the pointer.
- **`Shift` + wheel**, or a sideways wheel: pan.
- **Drag**: pan. **`Shift` + drag**: select bases. **Click**: place the cursor. **Double-click**: zoom in.
- **Click a feature, primer, read, variant or hit**: select it; its details appear in the status bar.
- **Drag the thin line under a track**: make it taller or shorter. Click a group's header line to fold it.
- The selection is shared with the other views: selecting here moves the Sequence view.
- **Right-click** gives the menus of the thing under the pointer (feature, primer, read, variant, track, group, ruler). On a selection: **Highlight Selection…**, **Recap Tracks Here…**, **Export This Region as Image…** ([section 8](#c8-s8)).

<a id="c8-s4"></a>

## 4. The rows that are always there

- **Bases**: letters when zoomed in far enough, a line otherwise. Pinned.
- **Features**: your features. Pinned.
- **Primers**: only when the file has primer sites.
- **Query hits**: only after a Local Align with hits ([section 1](#c16-s1)).
- **GC %**: hidden by default; 20–80 % with a dotted line at 50 %.
- One or more rows for every track you load.

<a id="c8-s5"></a>

## 5. Reads (BAM files)

- **Load**: **Import > Tracks > Track File (GFF, GTF, BED, bigWig, bedGraph, VCF, BAM)…** and pick the `.bam`.
- The file must be **sorted by position** and have an index (`.bai` or `.csi`); DNAtelier builds one beside the file if there is none. Only BAM is read (no CRAM or SAM).
- A BAM gives **3 rows**: *name* (coverage), *name variants* and *reads*.
- Reads are drawn only when the view is narrower than **30,000 bp** (a setting); wider views show coverage.
- **Coverage**: the bar is split by base colour where more than **20 %** of the reads differ from your sequence. Scale: linear, log2, log10 ([section 7](#c8-s7)).
- **Reads**:
    - **Mismatch**: a small mark in the base's colour (A green, C blue, G orange, T red).
    - **Insertion**: a thin purple bar; 10 bp or more is a wide outlined bar with `+N`.
    - **Deletion**: a gap with a line through it.
    - **Clipped ends** (10 bases or more that the aligner did not align): the end fades to orange; hover a read for the numbers. *Show clipped read ends* in Settings turns the fade off.
    - Reads with `MAPQ 0` are faded.
    - **Hover a read**: its details in a tooltip. **Click a read**: its span is selected.
- **Colour reads by** (Settings > Alignment): **Pair orientation & insert size** (default), **Strand**, or **None**. The **?** legend shows every colour.
- **The variants row**:
    - A **consensus change**: at least **80 %** of the reads, and at least **5** reads deep, disagree with your sequence. It is a solid box, and a red ▾ above the coverage at any zoom.
    - A **variant**: a minority of at least 20 %, drawn faded with its share.
    - Orange `N reads break here` marks where reads stop matching (an insertion, inversion or rearrangement edge); red hatched `no reads` marks a stretch nothing covers.
- **Using a change** (right-click it):
    - **Change the Sequence to Match**: writes it in, one undo step each. After an insertion or deletion, the track no longer lines up: map the reads again.
    - **Annotate This Variant**: adds a `variation` feature with a note `N of M reads (P %) in <file>`.
    - On the row: **Apply All Consensus Changes to Sequence (N)**, **Annotate All Consensus Changes (N)**.
- **Settings > Alignment** has the thresholds above (all settings are listed in [Annex D](#annex-d)).

- **Export > Alignments (SAM)** writes a loaded BAM back out as plain SAM (whole file).

<a id="c8-s6"></a>

## 6. Other tracks

- **Same menu**: Import > Tracks > Track File…. Pick several files at once: a group is made named after their folder. Dropping a file on the window opens it as a *sequence*, not a track.
- **Kinds**:
    - **GFF / GTF**: asks which feature types to import, and whether to keep *Colour* and *Note*.
    - **BED, VCF, bigBed**: no questions. A VCF item is named `ID REF>ALT`, and its REF bases are checked against your sequence.
    - **bigWig, bedGraph, wig**: signal tracks.
    - **BAM**: [section 5](#c8-s5).
- A different sequence name, items beyond the end or VCF bases that do not match load anyway, with a warning: check that it is the right file.
- A linear sequence with items across the origin offers **Make Circular and Re-import**.
- **Track hubs** (UCSC): **Import > Tracks > Track Hub (UCSC)…**.
    - Type a hub address or pick a folder, then **Read**; choose the genome. The address is the hub's **`hub.txt`**; do **not** paste the link of a Genome Browser page (`genome.ucsc.edu/cgi-bin/hgTracks?…`).
    - A tree lists the tracks, all ticked. **Only bigWig and bigBed** are read; the others are listed as `not read`.
    - **Show the tracks on the open file**, or **Import the hub's genome with the tracks** (a new tab, saved as a new `.dnatelier`; the download size is shown first).
    - **Copy the files to:** a folder (required for a remote hub).
    - Tracks the hub hides load hidden: tick them in the Tracks panel.
    - While the files copy, **Hide** (or Esc) puts the window away: the copy goes on, its pill in the status bar counts the files, and the tracks load when it ends (hidden: when you click the pill, "Done, click to see"). **Cancel All** (or the pill's ✕) stops every file.

<a id="c8-s7"></a>

## 7. The Tracks panel and track menus

- Two tabs: **Tracks** and **Regions** ([section 8](#c8-s8)), with a filter box and **Select All**.
- **Show**, **Hide**, **Fit All Vertically** (every shown track at most its natural height).
- Each row has an 👁 eye (click to show or hide; on a group, all of it), a colour swatch, the file type and a 📌 pin (a pinned row stays at the top while the others scroll).
- **Click** a track scrolls to it. **`Ctrl`/`Shift`+click** selects several. **`F2`** renames the label. **Drag** reorders, or drops into a group.
- **Right-click** a track, in the panel or in the view. It acts on every selected track. Menus:
    - **Hide / Show**, **Pin Track**, **Rename…**
    - **Display**: **Expanded**, **Condensed**, **Dense**, **Height…** (6–4000 px), **Reset Height**
    - **Scale** (coverage and signals): **Linear**, **Log2**, **Log10**
    - **Signal**:
        - **Draw As**: Bars, Line, Heatmap
        - **Value per Pixel**: Mean, Highest
        - **Range**: Automatic, Shared with Its Group, **Fixed…**
        - **Regions Above Threshold…**: the stretches above a **threshold**, written as features or as highlights.
        - **Overlay in One Row (N)** of several signals, and **Separate the Overlaid Tracks**
    - **Colour**: **Choose…**, **Light to Dark over These Tracks…**, **Back to Their Own Colours**
    - **Items** (annotation tracks): **Next Item**, **Previous Item**, **Export Items as BED…**, **Copy to Features…**
    - **Group**: **Move to Group**, **Remove from Its Group**, **Group by Name…** (by the first 1–6 parts of the names), **Rename Group…**, **Ungroup**
    - **Remove from This Window…**: the files are not touched; **it cannot be undone**. File > Remove Tracks… removes them all.
- **Copy to Features…** turns track items into real features of your sequence (one undo step); items already there are skipped.

<a id="c8-s8"></a>

## 8. Regions, recap and images

- **Highlight**: select bases, right-click > **Highlight Selection…** (a name and a colour). Bands run across every track. **Highlight This Item** does the same for a track item.
- The **Regions** tab lists them. Double-click goes there; buttons: **Recap**, **Colour…**, **Delete**, **Import…** and **Export…** (BED files).
- **Recap Tracks Here…** / **Recap**: one table for the region, per track, with Items, Mean, Min, Max, Sum. **Copy**, **Export CSV…**.
- **Export This Region as Image…**: SVG or PNG (1600 px wide by default) of the tracks as shown, for one span.

<a id="c8-s9"></a>

## 9. Good to know

- **Tracks are not edited here.** There is no way to edit, delete or add an item of a track file, and DNAtelier never writes a track file back.
- **Tracks do not follow your edits.** Insert or delete bases and the track items and reads stay where they were, so they are off by that many bp. Map the reads again after changing the sequence.
- **Tracks are kept only in a `.dnatelier` project** (File > Save as Project (.dnatelier)…): their order, groups, colours, display and highlights. The project stores the path of each track file, not its data. A GenBank file keeps none of it.

<a id="c8-s10"></a>

## 10. From the command line

- `DNAtelier-cli variants PLASMID.gb READS.bam [--apply NEW.gb]`: where the reads differ from your sequence; `--apply` writes the consensus changes to a new file. A BAM with several references needs `--seqid`.
- `DNAtelier-cli recap SOURCE [START..END]`: what every track holds at a place.
- `DNAtelier-cli print SOURCE START..END OUT.svg|.png|.tif`: the same region as a picture.
- `DNAtelier-cli track-features GENOME TRACK --out NEW.gb`: a track's items written as features of the sequence.
- `DNAtelier-cli signal-regions SIGNAL --threshold T`: where a signal stays above a value.
- `DNAtelier-cli hub list|get SOURCE`: a UCSC track hub, listed or copied. `get` uses the network.

`SOURCE` is a sequence file or a `.dnatelier` project; a project brings its tracks with it, so `--track` is only for tracks that are not in one. The flags are in [Annex C](#annex-c).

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

Features move with their bases when you edit ([chapter 3](#chapter-3)). They are saved in the GenBank file.

<a id="c9-s2"></a>

## 2. Make a feature

Select the bases ([chapter 3](#chapter-3)), then:

- **Feature > New Feature from Selection…** (`Ctrl+T`), or right-click the selection > **Add Feature…**. With only the cursor between two bases, right-click > **Add Feature Between Bases…** adds a site there (`340^341`).

![The New Feature dialog with 5 numbered areas](images/feature_dialog_annotated.png)

- **1 · Type.** A list of the usual types; you can type another one. A new feature takes its type's usual colour and direction.
- **2 · Location.** Filled in from the selection. You can edit it:
    - `10..200`
    - `complement(10..200)` for the reverse strand
    - `join(1..50,80..120)` for a feature in several parts
    - `<10..200` or `10..>200` when it is cut at an end
- **3 · Direction.** **Forward →**, **Reverse ←** or **None (no arrow)**.
- **4 · Color.** A button showing the colour; click to choose another. Until you do, the feature keeps its type's colour.
- **5 · Qualifiers.** One `key=value` per line (`gene=lacZ`, `note=my note`).

The dialog says **Invalid feature** when the location or a qualifier cannot be read.

<a id="c9-s3"></a>

## 3. Edit, hide and delete a feature

- **Edit**: double-click the feature (in the sequence, the map or the table), or select it and press `Ctrl+E`, or right-click > **Edit feature**. It opens the same dialog.
- **Right-click a feature** (in the sequence view, the map or the table):
    - **Delete feature**
    - **Hide feature** / **Show feature**
    - **Edit feature**
    - for a CDS only: **Show in Protein View** (selects it and switches to the file's Protein tab, or opens one), **Copy Translation** and **Show Translation** ([chapter 6, section 3](#c6-s3))
- **Hidden** is a display choice: the feature stays in the file, the table (greyed) and the search, it is only not drawn.
- **Recolor Annotations by Type** (Feature menu) gives every feature its type's standard colour. One undo step.

<a id="c9-s4"></a>

## 4. The Features view

A view you can place in any pane (in the default layout it is under the map). Here it fills a whole pane, so every column shows.

![The Features view in a pane of its own, with 3 numbered areas](images/features_view_annotated.png)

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
    - **Domains under their CDS.** The domains written to the file by **Add Domains as Features** ([chapter 11, section 3](#c11-s3)) are listed as sub-features of their CDS: indented rows directly under it, whatever the sort. A CDS that has some shows an arrow (▾ open, ▸ folded): click it, press `Left` / `Right`, or right-click > **Hide Domains** / **Show Domains**. A domain is a feature like any other (Visible box, right-click menu, `Delete`, selection shared with the other views, Undo). Selecting a folded domain from the sequence unfolds its CDS; a filter shows what it finds, folded or not. A domain whose CDS has been deleted or renamed becomes an ordinary row.

### The Display panel

The toolbar button **Filters** (or **View > Display Filter**, `Ctrl+Shift+F`) opens a panel on the right (shared place with the History: one at a time).

![The Display panel, with 1 numbered areas](images/features_annotated.png)

- **1 · The panel.**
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

![The Features Database tab, with 2 numbered areas](images/features_db_annotated.png)

- **1 · The list.** A **Filter features…** box, then the columns **Name**, **Type**, **Source** and **Length**. Click a title to sort.
- **2 · The buttons.**
    - **Import…**: the named features of GenBank or `.dna` files.
    - **Sources**: which sources are used (here, and by Detect and the Plasmid Checkup).
    - **Help**.
- **Add yours**: right-click a feature in the table > **Add to Features Database** (single-part features; genes are skipped), or the tab's **Import…** (GenBank or `.dna` files: the named features they hold).
- **Remove one**: right-click it for **Delete from the Features Database**. Only your own *Local* entries can be deleted; a published source is switched on or off with **Sources**.

<a id="c9-s6"></a>

## 6. Keeping the protein in step

Update /translation Now and Keep /translation up to Date (Feature menu): [chapter 11, section 5](#c11-s5).

<a id="c9-s7"></a>

## 7. Exporting features

**Export > Features** writes **GFF3…**, **BED…** or **NCBI Feature Table (.tbl)…**.

A feature that sits between two bases (`340^341`) covers no base: GFF3 writes it with the attribute `interbase=1`, BED as a zero-length interval, and the NCBI feature table leaves it out (the status bar says how many).

<a id="c9-s8"></a>

## 8. From the command line

- `DNAtelier-cli inspect FILE.gb`: length, circular, and every feature with its position, strand and (for a CDS) protein. **Run it before acting on a plasmid.** `inspect genome.fa#chr2` gives one record of a multi-record file in full.
- `DNAtelier-cli feature FILE.gb NAME`: one feature (a label, case ignored, or `#INDEX`), its bases in its own direction and the protein of a CDS.
- `DNAtelier-cli export FILE gff3|bed|tbl OUT`: the features alone, in the format a submission or a browser wants.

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

![The New Primer dialog with 2 numbered areas](images/primer_dialog_annotated.png)

- **1 · Name.** Required, at most 60 characters. The first free `primer1`, `primer2`… is suggested, already selected: type to replace it.
- **2 · Sequence.** 8 to 200 bases.

Under the boxes, the dialog checks the primer as you type (250 ms after you stop). Each line has a mark: ✓ fine, **?** a warning, ✗ a problem.

- **Length** and **Tm** of the whole primer, with the PCR conditions of Tools > Settings > Primers.
- **The checks** (the limits are in Settings and can be changed):

| Check | ✓ | ? | ✗ |
|---|---|---|---|
| Tm | 52 to 65 °C | within 7 °C outside | further |
| GC | 40 to 60 % | within 10 % outside | further |
| 3′ clamp | 1 to 3 G/C in the last 5 bases | otherwise | never |
| Hairpin ΔG | | below −2 at the 3′ end, or −3 anywhere | below −6 |
| Self-dimer ΔG | | 3′ end below −5, or −9 anywhere | 3′ end below −8, or −12 anywhere |

- **Binds here**: where it binds in this sequence (`2,001–2,022 → exact`, `3,351–3,369 ← 2 mismatches`), or ? if nowhere.
- **Non-specific (sequence)**: ✗ if the whole annealing part binds more than once; ? if its 3′ end (last 12 bases, exact) also matches elsewhere.
- **Non-specific (genome)**: the same against a background genome ([section 6](#c10-s6)). It says `no genome set (Primers → Options)` until you choose one.

**Save** puts the primer in the database. Edit one later from the database tab ([section 5](#c10-s5)) or by right-click.

<a id="c10-s3"></a>

## 3. The Primers view

The primers that bind the open sequence, as a view you can place in any pane. Here it fills a whole pane, so every column shows. The line above the list says how many (`7 primers on this sequence`).

![The Primers view in a pane of its own, with 3 numbered areas](images/primers_view_annotated.png)

- **1 · The columns.**
    - **👁**: the box that draws or hides the primer on the sequence
    - **Name**
    - **Sequence (5′→3′)**: a lower-case start is the tail
    - **Length**
    - **Tm °C**: of the bases that anneal at that site, the tail left out
    - **Match**: how it matches here, for example `Sequence, exact`
    - **Structure**: ✓, or the worst hairpin / self-dimer (`? self-dimer −11.3`)
- **2 · A primer.** One row per primer; it opens (▸) to show **one row per binding site** when it has several, the best first. Click a row to select the primer on the sequence; double-click to edit it.
- **3 · The buttons.**
    - **New…**: the New Primer dialog ([section 2](#c10-s2))
    - **Database…**: opens the Primer Database ([section 5](#c10-s5))
    - **Options…**: Settings > Primers ([section 4](#c10-s4))
- Right-click a primer for **Edit…**, **Delete from Primer Database**, **Import to This Sequence**, **Hide in This File**, **Hide This Site**, **Show All Sites**. With several primers selected the menu acts on all of them.

<a id="c10-s4"></a>

## 4. When a primer is said to bind

Tools > Settings > Primers (also **Primers > Options…**), "Primer binding". The numbers and their limits are on that page. What they mean:

- **3′ bases compared**: only these 3′-most bases are compared; the match then extends toward the 5′ end.
- **Of which exact at the 3′ end**: the polymerase starts at the 3′ end, so these bases never tolerate a mismatch.
- **Mismatches allowed**: in the compared bases, never in the exact 3′ ones. 0 finds exact sites only.
- **Minimum Tm of a site**: a site counts only if the bases that anneal there melt at this temperature or above. Mismatches count in the Tm.
- **Show only the best binding site by default**: a site is ranked by fewest mismatches in the last 5 bases, then fewest mismatches, then longest.
- **Primers list: a primer's sites along the sequence**: off, the sites under a primer in the Primers list are listed best first (the same ranking); on, in their order along the sequence.
- The mis-priming check ("3′ check"): how many 3′ bases are compared elsewhere, and how many mismatches are allowed (the *Non-specific* lines of [section 2](#c10-s2)).

<a id="c10-s5"></a>

## 5. The Primer Database

**Databases > Primer Database…** (`Ctrl+Shift+D`), or **Primers > Primer Database…**: a tab of the window that works with no file open.

![The Primer Database tab with 2 numbered areas](images/primer_db_annotated.png)

- **1 · The list.** One row per primer. Columns:
    - **In file**: ticked when the primer is part of the open file
    - **Name**, **Sequence (5′→3′)** (lower case is the tail), **Length**, **Tm °C**
    - **Match**: how many sites it has in the file open in this window
    - **Structure**: ✓ or the worst hairpin / dimer
    - **Added** (date), **Note**
    - Right-click: **Import to <file>**, **Edit…**, **Delete from Primer Database**.
- **2 · The buttons.**
    - **Delete** asks first.
    - **Import…**: `.tsv`, `.csv`, `.txt`, `.fa`, `.fasta`; a table needs a name then a sequence. One undo step. The same as **File > Import > Primers**.
    - **Export…**: FASTA, CSV or TSV. The same as **File > Export > Primers > Primer Database…**.
    - **Export for Ordering…** ([section 2](#c12-s2))
    - **Options…** ([section 4](#c10-s4)) and **Help**.

The table is the file `primers.tsv` in the data folder. It is read when the program starts, so edit it outside DNAtelier only while DNAtelier is closed.

<a id="c10-s6"></a>

## 6. Is the primer specific? The background genome

A primer that works on a plasmid may bind a genome elsewhere. Choose a genome in **Primers > Options…** (**Genome file**: a FASTA or GenBank file, possibly with several chromosomes) or with the toolbar's **Background genome** box, and tick **Also check a genome**. Then the **Non-specific (genome)** check:

- ✗ the whole primer binds somewhere in the genome
- ? only its 3′ end (last 12 bases, exact) does
- ✓ neither

A progress window (**Background Genome**, with Cancel) shows while it runs. A genome can also be fetched from NCBI: Import > DNA > Background Genome from NCBI…. Its window is not modal: while a genome downloads, **Hide** puts it away and its pill shows the megabytes so far; the genome opens (or becomes the background genome) when the download ends, or, hidden, when you click the pill.

<a id="c10-s7"></a>

## 7. From the command line

- `DNAtelier-cli order PRIMERS.csv NEW_FILE [--format idt|plain]`: the columns are exactly `id,sequence`. Every primer is checked first, and the output file must not exist.

<a id="chapter-11"></a>

# Chapter 11: The Protein view

<a id="c11-s1"></a>

## 1. What this chapter covers

- **How DNA is read as protein**: the translation drawn on the sequence, and the **genetic code** that decides it.
- **The Protein view**: one protein, its letters (one or three), its mass and charge, and tracks under it; and the buttons that ask online services about it: its **3D Structure…**, its **UniProt** entry and its **domains** ([section 3](#c11-s3)).
- **Detect ORFs**: finding the open reading frames of a sequence, annotated or not.
- **Codon tools**: codon usage tables, **Recode** a gene for a host, and **Recode** it into another genetic code (the same window).
- DNAtelier ships **no** codon usage table (the published ones carry no licence): you import or make your own.

<a id="c11-s2"></a>

## 2. The Protein view

Open it with the pane view picker (**Protein**, Views column). **Click a CDS** in any view (or right-click it > **Show in Protein View**, which switches to the file's Protein tab and opens one if there is none), or **select a stretch of DNA** (1 to 300,000 bases), and its protein appears.

![The Protein view of the Ampicilin CDS, with 5 numbered areas](images/protein_view_annotated.png)

- **1 · The title.** The CDS, its location and length (`Translation of S–E in frame +1` for a selection).
- **2 · The boxes and buttons**, from left to right:
    - **Letters**: one letter (`A`) or three (`Ala`; `Ter` for a stop, `Xaa` for an unknown residue, `Sec` and `Pyl` when the protein has them). One letter is the default. The same choice is on **Tools > Settings > Protein**, and the two follow each other; it is remembered.
    - **Frame**: `+1 +2 +3 −1 −2 −3`, only for a DNA selection (a CDS has its own frame).
    - **Match to UniProt ▾** finds the UniProt entry of the protein and stores it on the CDS. Its menu: **This Protein**, **Every CDS of the File**, and **Find Similar Proteins…** for a protein with no exact match ([section 3](#c11-s3)).
    - **Domains…** fetches the domains of the protein from UniProt and Pfam and draws them. **Add Domains as Features** shows when fetched domains are not in the file yet, and writes them there ([section 3](#c11-s3)). **Domains…**, **Add Domains as Features**, **This Protein** and **Find Similar Proteins…** need a CDS, not a stretch of DNA.
    - **3D Structure…** looks up or predicts a structure ([section 3](#c11-s3)). It is greyed with no amino acid before the first stop.
- **What the protein already has**, on the line under the title and the buttons, so you go online only for what it lacks:
    - under the title, its **properties**: `286 aa · 31.52 kDa · pI 5.92 · charge −4.4 at pH 7`;
    - under **Match to UniProt**, its UniProt entry (`P62593`, a link to uniprot.org), or *not matched*;
    - under **Domains…**, how many domains were fetched or written (*none fetched*, *out of date*);
    - under **3D Structure…**, the structure shown (`shown: AF-P62593-F1`: click it to bring back a 3D view you closed; hover for where it comes from) and the PDB entries the CDS links in its `db_xref` (`PDB 1BTL, 2XYZ`, six at most, then **+N**). Click an entry to show it in 3D: at once when it was got before, otherwise through the 3D Structure window, which sends only the code.
- **A structure got before opens by itself.** When the cache holds a structure for the protein (from AlphaFold DB with its accession, the PDB or ESMFold), the 3D view shows it as soon as the protein is shown: nothing is asked online. Press **3D Structure…** for another one.
- **3 · The letters.** Blocks of 10, rows as wide as the pane; the number of each row's first residue at the left, the end of each block numbered above. `*` is a stop (`Ter` with three letters). Fewer residues fit on a row with three letters; the tracks stay under each residue.
    - **Select letters** with the mouse: their codons are selected in the sequence, and every view scrolls there. What you select in the sequence is marked here (a blue bar and `[ ]`).
    - A selection inside the shown CDS keeps it shown; selecting another CDS switches to it.
- **4 · The track legend.** One check box per track: **Selection**, **Domains** (greyed while the protein has none: press **Domains…**), **Structure** and **Confidence** (these two need a 3D model), **Hydrophobicity**, **Size**, **Charge** and **Property**. Each ticked track is drawn under every line of letters; your choice is remembered. The **Domains** track draws one labelled bar per domain under the residues it covers, as a dashed outline with no fill in the colour of its source (UniProt teal, Pfam purple), in extra lines where domains overlap; hover a bar for its name, accession, source, type and range, click it to select its codons in the sequence.
- When the CDS contains features, a small list of them sits under the letters: click one to select it.
- A wide pane puts the 3D view beside the letters; a tall one puts it below.

<a id="c11-s3"></a>

## 3. 3D structure, UniProt and domains

Four things of the Protein view ask an online service about the protein. **Pressing a button is the consent: no question comes first, and nothing is sent before you press it.** The tooltip of each button, and the window that opens or the progress window that runs, say what it sends. The list of every service is in `PRIVACY.md`.

| You press | What leaves your computer | To |
|---|---|---|
| **3D Structure…** | the protein sequence (PDB, ESMFold, *Auto*) or only the UniProt accession (AlphaFold DB) | RCSB PDB, the ESM Atlas (Meta), AlphaFold DB |
| **Match to UniProt ▾**, *This Protein* or *Every CDS of the File* | **only the MD5 checksum** of each protein (32 letters and digits), never the sequence | UniProt |
| **Match to UniProt ▾**, *Find Similar Proteins…* | **the protein sequence and a contact email address** | EMBL-EBI (BLAST) |
| **Domains…** | **only a UniProt accession**; with none on the CDS, first the checksum of the protein, as the exact match does | UniProt, and InterPro for Pfam |

**If a connection fails** with *certificate verify failed*: every online feature trusts the certificates of your operating system, so a site your computer trusts works here. **Help > Troubleshooting > Self-Test… > Check Online Certificates** tries each service and says which one fails and why ([chapter 5, section 2](#c5-s2)).

### 3D structure

**3D Structure…** (a button of the Protein view) opens a window that finds a structure for the protein. Pick the source, then press **Get Structure** (it reads **Search PDB** with the PDB source and **List Entries** with Linked entries). Under the source, the window says which service the sequence goes to. The sequence leaves your computer only for the PDB, ESMFold and *Auto* sources.

- **Sources**
    - **Auto**: your cache first, then AlphaFold DB (when the CDS has a UniProt accession in its `db_xref`, or you type one), then the PDB, then ESMFold.
    - **PDB**: **Search PDB** lists the entries that have a chain like your protein, the closest first. Pick one and press **Show This Entry**.
    - **Linked entries**: **List Entries** lists the PDB entries the CDS links in its `db_xref` and those the PDB maps to its UniProt accession. Only the codes and the accession are sent.
    - **AlphaFold DB**: by UniProt accession (only the accession is sent). **Match to UniProt** gives the CDS one.
    - **ESMFold**: a prediction from the sequence alone, up to 400 amino acids, on Meta's ESM Atlas server.
    - **Local command**: your own AlphaFold / ColabFold / Boltz, as a command with `{fasta}` and `{pdb}` in it. Nothing leaves your computer.
- **The model.** It shows in the Protein view beside the letters (under them in a tall pane), drawn as a cartoon to begin with ([The 3D view](#c11-3d) below). The residues you select in the sequence are highlighted on it. Above it, what the database says about the structure (name, entry, method, resolution, identity, coverage, mean pLDDT). Its **✕** hides it.
- **Open 3D View in the Browser** shows a self-contained page (3Dmol.js): cartoon, sticks or surface, coloured by confidence (pLDDT, as AlphaFold DB does), rainbow or chain. **Save PDB…** keeps the file.
- A prediction is a model, not a measurement: the low-confidence (orange) parts are not reliable.
- **Import > Proteins > Protein FASTA (3D Structure)…** and **From NCBI (Protein)…** open this window on a protein with no DNA.
- **Import > Proteins > Structure File (PDB, mmCIF)…** opens a `.pdb`, `.ent`, `.cif` or `.mmcif` file of yours (a binder you designed, a prediction made with AlphaFold 3, Boltz or Chai) as **a tab of the window** (even with no file open), to look at. It is told by what it holds, not by its name. It is not matched to any protein of a file and nothing is sent online: the 3D view is the one described below, with **Open 3D View in the Browser** and **Save PDB…** (an mmCIF file is saved converted) above it, and the **Complex section** under it lists **every chain** (the target and the designed peptide alike) with its letters, and the ligands. Opening the same file twice gives two tabs, and closing a tab forgets it. Only the first model is read, and the first alternate location of an atom. An mmCIF chain with a name of more than one letter is shown under a free letter (up to 62 chains), and the confidence colouring is left to predictions fetched here: for a prediction of your own, colour by **B-factor** (it holds the confidence there).

<a id="c11-3d"></a>

### The 3D view

The structure is drawn in the Protein view itself. Drag to turn it, right- or middle-drag to move it, use the wheel to zoom, and double-click to fit it again. Hover over a residue or a ligand for its name.

- **The toolbar** along its bottom edge, from left to right:
    - **Style ▾**: *Cartoon* (flat ribbons on helices, arrows on strands, a thin tube elsewhere; the default), *Tube*, *Lines* (a thin backbone, for very large structures), *Sticks*, *Ball-and-stick* and *Spacefill*. Ligands are always drawn as balls and sticks, an ion as one sphere.
    - **Colouring ▾**: *Confidence* (pLDDT of a prediction, AlphaFold's colours), *Rainbow*, *Chain*, *Secondary structure*, *B-factor* (blue where the atoms hold still, red where they move), *Property*, *Hydrophobicity*, *Size*, *Charge*, and *Single Colour…* (a colour you pick). The style and the colouring you choose are what the next structure opens with; **Settings > Protein** holds the same defaults.
    - **Side chains** (`S`): the atoms of the highlighted residues. **Labels** (`L`): a label on each highlighted residue (`K42`; `B:K42` in a partner chain) and ligand (`ADP A902`); past 30 residues, only the first and last of each run. **By element** (`E`, on by default): nitrogen, oxygen and sulphur atoms in their element's colour, carbons in the colouring.
    - **Measure** (`M`): click two atoms; a dashed line shows the distance in Å. A third click starts a new pair. Its menu has **Clear Measurements**.
    - **Fit** (`F` or `Home`) and **Background ▾** (the theme's, white or black).
    - **Save image ▾**: **Save as PNG…** (twice the size of the view, sharp in print) or **Copy**.
- **The highlight.** The selected residues keep their colours and the rest turns pale grey. Nothing changes shape.
- **The Complex section**, under the protein's letters, lists what else the structure holds: each **partner chain** (another protein, or DNA or RNA, drawn through its phosphates) as read-only letters with its chain, name and length, the **ligands** as chips (full name on hover), and **Show water**. Copies of your own protein (the other half of a homodimer) are not partners: they follow your selection. Click **Complex** to fold the section away.
- **Two selections.** Selecting letters of a partner chain, clicking a ligand chip, or clicking a partner residue or a ligand in 3D (`Shift` adds) makes the **3D-only selection**: it stays in the Protein view and its 3D view, and the sequence's selection does not move. Clicking a residue of your protein still selects its codons. Both selections are highlighted together. `Esc` (in the 3D view or the Complex section) or a click on empty space clears only the 3D-only selection; it is also cleared when another protein is shown or the view closes.
- **A ligand's right-click menu**: **Select the Residues Around It** selects the codons of your protein's residues within the binding-site radius (5 Å by default, **Settings > Protein**; the sequence's selection runs from the first to the last of them, and the 3D view highlights only the site's residues) and adds the partner residues to the 3D-only selection. **Centre on It** turns the view around the ligand. **Hide** or **Show** it.
- **Large structures**: Sticks, Ball-and-stick and Spacefill still draw past 30 000 atoms (**Settings > Protein**), and the status bar says turning will be slow.
- There is no molecular surface in the Protein view: **Open 3D View in the Browser** has one.

<a id="c11-bg"></a>

### Background processes

A lookup or a download that takes a while does not have to hold the window. At the right end of the status bar, **each running process has a pill**: its name, its progress (*3 of 12*, a percentage, or a moving bar when the end is unknown), **Show** and a **✕** that cancels it. It covers Match to UniProt, Domains…, Find Similar Proteins, the 3D structure window (its fetch and its PDB search), the update download, the **Background Genome** download, the **Track Hub** copy, the install of **pLannotate / the Optional tools**, **Align Folder** and **Synthesis** runs. Three processes or more fold into one **N running ▾** button whose menu lists them with the same **Show** and **Cancel**.

- **Hide.** The progress window of a lookup has **Hide**; **Esc** and the window's ✕ do the same. The window goes away, **the work goes on**, and a window that blocked the main window (Match to UniProt, Domains…) stops blocking it: edit, open files and switch tabs meanwhile. **Show** on the pill brings the window back. Only **Cancel** (in the window, or the pill's ✕) cancels. The 3D structure window hides the same way, and so do the three windows that are not modal any more: the **Background Genome** download (File > Import > DNA > Background Genome from NCBI…; its pill shows the megabytes so far), the **Track Hub** copy (its pill counts the files) and the install of pLannotate or the Optional tools (its pill shows how long it has run). Their **Hide**, Esc and ✕ only put the window away; the window's own **Cancel** (**Stop** for the install, which Esc no longer kills) is what ends the work, and a pill's ✕ does the same and brings the window back to say how it ended. The update download has no **Hide** (closing its window cancels the download), and Align Folder and Synthesis live in their tab (**Show** switches to it).
- **A result waits for you.** When a process whose window you hid ends, **nothing pops up**: its pill says *Done, click to see*, *Failed, click to see* (in red) or, when you must choose, *Choose a match* (the UniProt pick list, the similar proteins). Click it to open the result; the small ✕ dismisses it (a dismissed pick list stores nothing). A window you never hid behaves as it always did: its result appears at once. A result is stored on the CDS as it is *when you click*: a CDS that changed meanwhile is skipped.
- **Closing the file or the Protein tab** cancels, without a word, the lookups that belong to it. Downloads and the update go on.
- **One at a time.** Find Similar Proteins still runs one search at a time; the other lookups can run side by side, each with its pill. A tool opened again while its process runs hidden (a similarity search, the 3D structure of the same protein, the Background Genome download, the Track Hub copy, the install) shows the window it already has. Those three go on when you close the file they were started from (the genome opens, the tracks load, in the window in front; tracks meant for a file that is closed are copied but not loaded).
- **Grey pills.** A job with no window (the recovery copy being written, the check of the Optional tools, an analysis of a sequence over 50 kbp) is a grey pill with no button, shown after a second.

### Match to UniProt

**Match to UniProt ▾** finds the UniProt entry that has **exactly** the sequence of the CDS and stores it on the CDS as a `db_xref` (`UniProtKB/Swiss-Prot:P62593` for a reviewed entry, `UniProtKB/TrEMBL:…` for an unreviewed one). It is the key to AlphaFold DB (with an accession, the **Auto** source of the 3D structure window finds the model) and to **Domains…**.

- **What is sent**: the MD5 checksum of the protein, to UniProt (`rest.uniprot.org`: UniParc, then UniProtKB). The progress window says so while it runs (*Looking up the checksum of Ampicilin at UniProt (only the checksum is sent)…*).
- **This Protein** matches the CDS shown (it needs a CDS, not a stretch of DNA). **Every CDS of the File** matches each CDS that has no UniProt `db_xref` yet, in file order, with a progress bar, **Cancel** and a short pause between requests; **Cancel** stores nothing.
- **Which entry.** One entry: it is stored. Several identical entries (a conserved enzyme can have dozens): the reviewed (Swiss-Prot) ones come first; if several are reviewed, the one whose organism is the file's source organism. If it is still ambiguous, a table lists them, reviewed entries and those of the file's organism first: **accession** (click it to open the entry on uniprot.org), **protein** name, **organism**, **status** (*Swiss-Prot, reviewed* or *TrEMBL, not reviewed*), gene, length, and whether the organism is the file's. **Pick one, or leave it empty**: DNAtelier never guesses among many. In a batch, these lists come one by one at the end, each skippable.
- **Nothing stored** when there is no exact match, when the sequence is known to UniParc but to no active UniProtKB entry (an obsolete record), or when UniProt cannot be reached (one line says why). A CDS with an internal stop codon or unknown residues is skipped, with its reason. A CDS that already has a UniProt `db_xref` is never overwritten.
- **Undo.** One **Ctrl+Z** takes back everything one press stored, a whole batch included. A last window says in plain sentences what happened (for example *3 CDS matched exactly one UniProt entry…*, *1 CDS has no exact match in UniProt*) and lists every CDS with its result and the entry stored: accession, protein, organism and status.

**No exact match? Find Similar Proteins….** A variant, a codon-optimised and mutated design, a truncated or uncharacterised protein has no exact match, but a close relative can still tell you what it is. The result window of **This Protein** has a **Find Similar Proteins…** button when nothing matched, and the **Match to UniProt ▾** menu has the same entry (for the CDS shown) to search at any time. It searches **Swiss-Prot** (the reviewed UniProt entries) with **BLAST at EMBL-EBI** (`blastp`), keeping matches whose e-value is 0.001 or better.

- **What is sent: the sequence and an email address.** Unlike the exact match, **the protein sequence itself** (not a checksum) goes to the BLAST service of EMBL-EBI (`www.ebi.ac.uk`), together with a **contact email address**, which EBI requires with every search (it is used only to reach you if a search misbehaves). DNAtelier asks for the address, in a small window, the first time you search and keeps it in **Settings > Protein** (*Contact email address*); it sends nothing else about you. Do not use it on a protein you must keep confidential.
- **It runs in the background.** It usually takes **under a minute** (longer when the service is busy), and the progress window says so. It says what happens (*Sent to the EBI BLAST service*, *still searching…*, *Reading the results…*) and has **Cancel**; it does not block the program, so you can keep working (**Hide** puts its window away; the status bar keeps its pill). Only one search runs at a time, and DNAtelier asks for the answer every 5 seconds. A busy or failing service, or a search that has not finished after 10 minutes, gives one line saying so and stores nothing. If you edit the CDS meanwhile, nothing is stored.
- **The table.** The best 10 matches, best first: **accession** (click to open the entry on uniprot.org), **protein** name, **organism**, **identity** (the same amino acids in the alignment), **coverage** (the part of your protein inside the alignment) and **e-value** (the chance of such a match by luck: the smaller, the better). A 95 % identity over 100 % of the protein is a close relative; 30 % over half of it is a distant one.
- **Storing a pick.** **Store as Similar Protein** writes `/inference="similar to AA sequence:UniProtKB:ACCESSION"` on the CDS: the file says *similar to*, never *is*. It is **not** a `db_xref`, so it gives no accession to AlphaFold DB or to **Domains…** (domains are not fetched for a similar protein), and it does not stop a later exact match from storing its own `db_xref` beside it. A second pick replaces the first. It is one undo step (**Ctrl+Z**). Closing the table without picking changes nothing.

### Domains

**Domains…** shows where the known domains of the protein lie, on the letters and on the DNA. Like **Match to UniProt**, it needs a CDS.

- **What is fetched.** From **UniProt**: Domain, Repeat, Zinc finger, DNA binding, Motif, Signal peptide, Transit peptide and Transmembrane features (not Region, Coiled coil, Compositional bias or single-residue sites). From **Pfam**, through the EBI's InterPro: the entries of type domain, repeat or motif (not families). Both are on by default; **Tools > Settings > Protein** has a check box for each (**UniProt domains**, **Pfam domains**).
- **What is sent**: the UniProt accession in the CDS's `db_xref`, to UniProt (`rest.uniprot.org`) and, for Pfam, to InterPro (`www.ebi.ac.uk/interpro`). With none, the exact-match search of **Match to UniProt** runs first and sends only the MD5 checksum of the protein; if it finds one entry, that is used and stored on the CDS as `db_xref` (one undo step), and if several are identical, you choose. The progress window says what is being asked. Answers are kept 30 days on this computer.
- **To use another entry** than the CDS's own (a related protein, an isoform), put its accession in the CDS's `db_xref` first (`UniProtKB/Swiss-Prot:P62593`), or give `--accession` to `DNAtelier-cli domains`. An entry that is not this protein is mapped onto it residue by residue, with its identity said, and a warning when the two differ much: check what lands where. Domains that fall outside the protein are left out.
- **Where it shows.** In the **Domains** track of the Protein view, and as labelled bars in the sequence view (the same dashed outline, no fill, so they are told from the filled bars of regular features), in lanes under the CDS where they overlap (hover for the details, click to select the bases). They follow the strand and the joins of the CDS, and a CDS across the origin of a circle. The fetched domains are a **preview**: held by the open file, not saved in a `.dnatelier` project. If the protein of the CDS changes (an edit of its bases), the preview is hidden and the view says **out of date, press Domains… again**. With no network, one line says so and the file is not changed.
- **Add Domains as Features** writes the fetched domains to the file as `misc_feature`s, one undo step, each with a `/label` (the domain's name), a plain `/note` (source, type, accession, amino acids, which CDS), the standard `/db_xref` (`PFAM:PF13354` and `InterPro:IPR…` for Pfam) and DNAtelier's own `/DNAtelier_domain` qualifier, which lets the program recognise the feature as a domain of that CDS when the file is opened again (it draws it in the same colour and in the Domains track). Other programs see a plain `misc_feature`, and the NCBI table and GFF3 exports leave that qualifier out. The **Features** list shows them as sub-features of their CDS ([chapter 9, section 4](#c9-s4)). A second **Domains…** does not add the domains already written.

<a id="c11-s4"></a>

## 4. The genetic code

- **Where**: the second toolbar row, **Genetic code:** and a button such as **Code 1**. Click it for the list (`N – Name`, one checked), then your own codes, then **Manage codon tables…**.
- **It is a setting, not part of the file.** It is kept in **Tools > Settings > General > Genetic code**, with **Allow alternative start codons** (off) and **Show the genetic code in the toolbar** (on); the code is `1 – Standard` by default and every file opens with it. A file carries only `/transl_table` for each CDS, which wins for that CDS. A `.dnatelier` project carries the code in use.
- **Codes**: every NCBI table (the toolbar, Settings, Recode CDS and the editor all list the same codes), plus:
    - **101 Syn61** and **102 Syn57**: recoded *E. coli* (some codons removed, shown as `X`)
    - **your own codes**: numbers 110–254
- **Codon tables…** (a window): a chart of the 64 codons (amino acid, **can start a protein** check box, usage per thousand), with a **Genetic code** row and a **Codon usage** row to save, duplicate, import, export and delete tables. Changing a built-in code makes a copy `… (edited)`: NCBI and recoded codes never change. **Use** scores genes against the codon usage table.
- **Codon usage tables are CSV**: `# name:`, `# source:` comment lines, then `codon,aa,per_thousand[,start]`. Exactly 64 codons; RNA `U` is read as `T`. A plain `codon,frequency` list also works. `demo/codon_usage_ecoli.csv` is an *approximate* *E. coli* K-12 table for trying things.

<a id="c11-s5"></a>

## 5. Keeping `/translation` in step

- **Feature > Keep /translation up to Date** (on by default): when you save a GenBank file, the `/translation` of every CDS that has one is recomputed from its own bases, `/codon_start` and `/transl_table`.
- **Feature > Update /translation Now**: the selected CDS, or all when none is selected. One undo step: `Updated /translation of N CDS(s) … (Ctrl+Z undoes it).`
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
- `DNAtelier-cli structure FILE.gb --cds NAME --out FOLDER [--source auto|pdb|alphafold|esmfold] [--accession P12345] [--pdb 1BTL]`: the 3D structure window with no window ([section 3](#c11-s3)). It writes the PDB file (`FOLDER/NAME.pdb`, never overwriting) and prints what the window's info panel shows (source, entry and link, method, resolution, organism, identity, coverage, chains, mean pLDDT). `auto` is the window's Auto (cache, AlphaFold DB with an accession, PDB, ESMFold) and shares its cache; the accession is the one in the CDS's UniProt `db_xref` unless you give one. `pdb` takes the best entry of 90 % identity or more, with no list to pick from; `--pdb CODE` fetches one entry. The *Linked entries* and *Local command* sources are not offered. **It uses the network** and, for the PDB, ESMFold and `auto` sources, sends the protein sequence.
- `DNAtelier-cli match FILE.gb --cds NAME` or `--all`, `[--pick ACCESSION] [--write NEW.gb]`: Match to UniProt with no window ([section 3](#c11-s3)). Each CDS answers `matched` (with the accession and whether it is reviewed), `choose` (the candidate entries, none stored: `--pick ACCESSION` with `--cds` chooses one), `no_exact_match`, `obsolete` or `skipped` (an internal stop, or a UniProt `db_xref` it already has, which is never overwritten). Nothing is written unless you give `--write NEW.gb`, a new file with the accessions added as `db_xref`. **It uses the network** and sends only the MD5 checksum of each protein, never the sequence.
- `DNAtelier-cli match FILE.gb --cds NAME --similar`, `[--email ADDRESS] [--pick ACCESSION --write NEW.gb]`: Find Similar Proteins… with no window ([section 3](#c11-s3)). It answers the best 10 Swiss-Prot hits as JSON (`similar`: accession, name, organism, `identity_percent`, `coverage_percent`, `evalue`, `inference`), best first, or `[]` with a warning. `--pick` with `--write` saves a new file with `/inference="similar to AA sequence:UniProtKB:ACCESSION"` on the CDS, never a `db_xref`. **It sends the protein sequence (not a checksum) and a contact email address to EMBL-EBI's BLAST service**, takes under a minute, and works on one CDS (`--cds`), not `--all`. The address is `--email ADDRESS` (this run only) or the one saved in Settings > Protein; with neither, nothing is sent.
- `DNAtelier-cli domains FILE.gb --cds NAME [--accession P12345] [--no-uniprot] [--no-pfam] [--write NEW.gb]`: the Domains… button with no window ([section 3](#c11-s3)). With no `--accession` it uses the one in the CDS's `db_xref`, and else runs the exact match first (an ambiguous match gives a warning and no domains until you give `--accession`). The answer lists each domain (source, type, name, accession, amino acids, bases, lane) and the domains already in the file as features. `--write NEW.gb` saves a new file with them added as features (never over an existing file, and nothing already written twice). **It uses the network** and sends only the accession (or, to find it, the MD5 checksum of the protein), never the sequence.

<a id="part-3"></a>

# Part 3 — The tools

<a id="chapter-12"></a>

# Chapter 12: Design primers, and PCR

<a id="c12-s1"></a>

## 1. Design primers for a region

Select the region to copy, then right-click > **Design Primers for This Sequence…**. It opens a **PCR** tab and designs at once. (A PCR tab can also be added with **＋** next to the view tabs.)

![The PCR tab after designing primers for 1,501 to 1,900, with 6 numbered areas](images/pcr_annotated.png)

- **1 · Template.** Select a region on it to design for it (the *Region* line says which). Editing the template clears the designed pairs.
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

- Every start and length in the allowed range is a candidate. Each primer gets a **penalty** (lower is better) for a Tm away from the target, GC outside 40 to 60 %, a last base that is not G or C, runs of identical bases, hairpins and self-dimers, and other places where its 3′ end binds in the sequence.
- The best 25 on each side are paired; a pair's penalty adds both primers' penalties, the Tm difference and any 3′ cross-dimer.
- On a circular template, primers and region may pass through the origin.
- If nothing fits, it says `No pair found: widen the search window, the length range or the Tm.` A region of about 25 bases or fewer gives no pair.

**What the product is.** The forward primer's tail, the template between the two primers, and the reverse complement of the reverse primer's tail. A primer with mismatches **overwrites** the template there. The product is shown in the right column (read only). The tab predicts the product only; it does not simulate annealing beyond the checks.

<a id="c12-s2"></a>

## 2. Order primers

- **File > Export > Primers > For Ordering (IDT plate, CSV)…**, or **Export for Ordering…** in the database tab. It uses the primers selected in the tab, else all of them.
- The dialog asks the **Format** (*IDT plate (CSV)* or *Name and sequence (CSV)*), the **Scale** and the **Purification**.
- A plate file fills a 96-well plate down the columns; more than 96 primers make one file per plate (`name_plate1.csv`, …).

<a id="c12-s3"></a>

## 3. From the command line

- `DNAtelier-cli pcr check|run PLASMID TARGETS.csv [--out DIR]`
    - `TARGETS.csv` has the columns `id,target`. A target is a feature name, `#INDEX`, or `START..END` (1-based, inclusive; START > END goes through the origin of a circular plasmid).
    - Up to 5 pairs per row with their checks, product size and penalty. `run` also writes `primers.csv`, `report.jsonl` and `settings.json` in a new folder.
    - Do not widen `--window` without the user's agreement.
- `DNAtelier-cli order` turns the chosen primers into a supplier's file ([the Primers view](#chapter-10)).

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

**Tools > Assembly** lists the methods; **Tools > Recombineering** is separate. Both open as a **tab** of the window (the same tab is shown again when you reopen it) and need no open file. A pane's view picker (Tools) offers them too.

![The Assembly tab with a Gibson design of 2 fragments, with 4 numbered areas](images/assembly_annotated.png)

- **1 · The top strip.**
    - **Method**: *Gibson / HiFi*, *Golden Gate*, *Restriction / ligation*, *KLD*. A **WIP** badge marks methods still being finished: Golden Gate and Recombineering.
    - **Fragments**: how many pieces (1 to 12; starts at 3). Reducing it asks before dropping a piece that already has a source.
    - Settings of the method ([section 3](#c13-s3)): **Overlap**, **Overlap Tm ≥**, **Annealing Tm**, **Enzyme**.
    - **Circular product (plasmid)**: on by default.
    - **Full report…**: every junction, check and oligo in detail (tabs *Junctions*, *Checks*, *Oligos*).
- **2 · The fragment map.**
    - An empty box is dashed grey: *Fragment 2, click to choose a source*.
    - A filled box is a coloured arrow `2 · name` with a mini map of its features and its length.
    - Between two boxes, a **junction pill** shows what joins them, with ✓ (fine), **?** (warning) or ✗ (problem). Click it for the details.
- **3 · The product tile.** A ring (circular) or bar (linear) in the fragments' colours, with a dot per junction. It says `Product, when every junction fits` until it does, then `5,936 bp circular`. Click it to see the exact product below.
- **4 · The status and the buttons.** A line such as `✓ Every junction checks out: 5,936 bp circular product, 4 oligos. Perform assembly is ready.`, then:
    - **Design primers**: adds what the method needs to the ends ([section 3](#c13-s3)). It replaces any primers chosen before.
    - **Save fragments…**: writes each fragment as a `.gb` file in a folder you choose.
    - **Save primers to database**: adds the design's primers to the Primer Database ([chapter 10](#chapter-10)).
    - **Perform assembly**: opens the product in a new unsaved window named *Assembly product*, with the features moved into place and the primers that made the fragments drawn. Enabled only when every junction fits and no check is red.

### Choose the pieces

- **Click a grey box** (or its ▾): **Currently open files**, **Recently opened files** or **Browse…**. A source is a *copy*: editing the file afterwards does not change the fragment.
- **Use part of a file**:
    - **Selected stretch**: select bases in the view (or click a feature), then **Use as fragment**.
    - **PCR with two primers**: choose a **Forward primer** and a **Reverse primer** of the file (they must bind exactly); the fragment is their PCR product.
- **Reorder**: drag a box. Double-click a box (or right-click > **Reverse complement**) to flip it.
- **Right-click a fragment** for its menu: source, move, **Reverse complement**, **Clear this fragment**, and (Golden Gate, Restriction / ligation) which fragment is the vector.

<a id="c13-s3"></a>

## 3. The methods

The panel checks the fragments **as they are**. **Design primers** then adds what is missing, and the checks run again.

### Gibson / HiFi

- Neighbours fit when the end of one equals the start of the next over **at least 15 bp**.
- Settings: **Overlap** 20 to 40 bp (limits 15 to 60 and 15 to 80), **Overlap Tm ≥** 52 °C (40 to 75), **Annealing Tm** 60 °C (45 to 72).
- **Design primers** gives each junction the shortest overlap that reaches the overlap Tm, shared half on each primer as a 5′ tail (lower case). Primers are named `<fragment>-F` and `<fragment>-R`.
- Checks per junction: **ends fit**, **length**, **Tm**, **GC**, **unique** (red if the overlap occurs more than once), **hairpin** and **distinct**; also the product and that the circle closes.
- Linear or circular product.

### Golden Gate (WIP)

- **Enzyme**: *BsaI*, *BsmBI / Esp3I*, *BbsI* or *SapI* (SapI leaves 3-base overhangs, the others 4).
- Each fragment is cut at its sites; a junction fits when the right overhang of one equals the left overhang of the next. A **destination vector** is cut at exactly two sites facing away from each other.
- **Design primers** adds a tail to each primer: a `ttt` pad, the enzyme site, a spacer and the overhang, chosen from a validated set of 25 four-base overhangs.
- Checks: **enzyme sites in a fragment** (red: *domesticate*, mutate them), sites left in the product, and per junction **unique**, **not palindromic**, **orthogonal**, **GC mix**, **validated**.

**Try it** with `demo/demo_vector.gb`, `demo_insert.gb` and `demo_terminator.gb`: set **Method** to *Golden Gate* and **Enzyme** to *BsaI*, choose the three files as fragments 1 to 3, right-click Fragment 1 and tick **Destination vector**, then press **Design Primers**. Expect `✓ 2,620 bp circular` and 4 oligos.

### Restriction / ligation

- Extra controls: **Left end site** (default EcoRI), **Right end site** (default BamHI), and a list **Fragments cut by these sites (click one to use it)**: the digest of the source, each row `✓ a–b · N bp · end / end`, coloured when its ends do not fit the neighbours.
- A **vector** (a whole circular file is marked automatically) is cut at one or two sites; the longer arc is kept.
- Ends fit when they are the same kind (5′, 3′ or blunt) with the same overhang bases, whatever the enzyme.
- Checks: **ends fit**, **sites** (restored, destroyed, hybrid), **sites inside a fragment** (red), **vector self-ligation** (warning: dephosphorylate with CIP or rSAP), **orientation** (warning: a piece can go either way, so 2ⁿ products).
- There is nothing to design: *uses the sites the fragments already have*.

### KLD (mutate a plasmid by PCR)

KLD (kinase, ligase, DpnI) changes a circular plasmid by PCR around it, so you edit the plasmid and the tool designs the primers.

![The KLD page with 3 numbered areas](images/kld_annotated.png)

- **1 · Changes KLD can make.** A ticked list: *Mutation*, *Insertion*, *Deletion*, *Replacement* (`Insertion at 1,006: +8 bp ATCGATCG`). Untick one to leave it out.
- **2 · The primers.** `KLD-F` and `KLD-R` with their length and Tm. New bases are lower case. The forward primer starts at the change and runs right; the reverse starts just left and runs left. Up to 40 new bases ride on `KLD-F` alone; more are split between both.
- **3 · The settings.** **Annealing Tm** 60 °C (45 to 72), **Group changes within** 30 bp (1 to 500), **Warn for insertions above** 120 bp (1 to 500), **Copy primers**, **Save as new file…** (`<name>_KLD.gb`).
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

- Assembly works on **copies**: it never changes a source file, and there is no undo for it (nothing was changed). KLD is different: it works on the open file's real edits.
- **Design primers** replaces primers you chose before. A vector is cut, not amplified.

<a id="c13-s5"></a>

## 5. From the command line

Gibson, KLD and recombineering are on the command line. **Golden Gate and Restriction / ligation are not**: they exist only in the window.

- `DNAtelier-cli gibson check|run FRAGMENTS.csv [--out DIR] [--linear]`
    - The columns are `id,source` plus optional `region` and `orientation`. At least 2 rows; one bad row stops everything.
    - It designs the primers and checks the junctions as the panel does. The exit code is 1 for an error, **not** for a `bad` verdict: read `verdict`.
- `DNAtelier-cli kld check|run PLASMID.gb MUTATIONS.csv`: columns `id,mutation` in HGVS (`lacZ:p.Asp120Ala`, `lacZ:c.360G>C`, `o.1234_1240del`). Writes `<id>.gb` (with both primers), `primers.csv`, `report.jsonl` and `settings.json`.
- `DNAtelier-cli recombineering check|run GENOME.gb TABLE.csv [--primers-only]`: columns `id,region,cassette` (+ `orientation`); a cassette of `none` is a deletion with no primers. Each recombinant is a full copy of the genome, so use `--primers-only` when only the primers are wanted.

<a id="chapter-14"></a>

# Chapter 14: Restriction sites and digests

<a id="c14-s1"></a>

## 1. Restriction sites

- DNAtelier knows the common enzymes, including Type IIS enzymes (`BsaI`, `BsmBI`, `BbsI`, `SapI`…) and isoschizomers (`AarI` is also `PaqCI`). Both strands are searched, across the origin of a circular sequence.
- Enzymes that cut *only* methylated DNA (`BisI`, `BlsI`, `DpnI`, `GlaI`) are hidden by default. Blocking by methylation is **not** modelled.
- **Owned** marks the enzymes in your own inventory (a list kept in your data folder).

### Show them on the sequence

Open the Display panel (**Filters**, `Ctrl+Shift+F`, [chapter 9](#chapter-9)) and tick **Restriction sites** (off by default). The arrow beside it unfolds the criteria.

![The restriction sites criteria in the Display panel, with 1 numbered areas](images/restriction_annotated.png)

- **1 · The criteria.** All must hold:
    - **Sites**: how many times the enzyme cuts, from … to … (`any` = no limit; 0 to 0 shows the enzymes that do not cut)
    - **Size**: bases of the recognition site
    - **Palindromic**: Any / Yes / No
    - **Type IIS**: Any / Yes / No
    - **Ends**: Any / 5′ / 3′ / Blunt
    - **Needs methylation**: No (default) / Any / Yes
    - **Owned**: Any / Yes / No
    - Presets: **Unique 6+** (cuts once, site of 6 bases or more: the default), **Type IIS**, **All sites**.

**How a cut looks.** In the sequence view the enzyme's name stands above the bases with a tick at the cut; in the map there is a tick and a name. **Hover** one for the cut drawn on both strands and its notation (`G^AATTC`); **click** an enzyme in the map to select its recognition site.

<a id="c14-s2"></a>

## 2. Restriction Digest

**Digest** in a pane's view picker opens it as a pane of its own, which is what the picture shows. It never changes the sequence.

![The Digest view with AatII and BamHI ticked, with 5 numbered areas](images/digest_annotated.png)

- **1 · The filter.** A box (**Name or site**: it matches names, aliases and site text), the same criteria and presets as the Display panel but its own copy, starting at *every enzyme that cuts*. A line says how many enzymes are shown and how many cut this sequence.
- **2 · The enzyme list.** The box before an enzyme is the tick that puts it in the digest. Click a title to sort. A tick stays when the filter hides the enzyme.
- **3 · The fragments.** **Size (bp)**, **From**, **To**, **Ends** (`AatII – BamHI`), largest first. A circular sequence gives as many fragments as cuts. **Click a row** to select the fragment in every view and pin its two cuts.
- **4 · The virtual gel.** Lane 1 is the ladder, then one lane per digest, with the enzyme names above. Band height follows the log of the size; larger fragments are brighter. **Click the ladder** to choose another: `1 kb` (default), `1 kb Plus`, `100 bp`, `100 bp Plus`, `50 bp` (generic ladders, not a maker's exact list).
- **5 · The digests.** **＋** adds another lane to the same gel (`Digest 2`), a tab's **✕** closes it.

<a id="c14-s3"></a>

## 3. From the command line

`DNAtelier-cli sites FILE.gb [--enzymes A,B] [--min-sites N] [--max-sites N] [--digest A,B]`

Read-only, one JSON answer. By default the unique cutters with a site of 6 bases or more. `--enzymes` lists exactly those (aliases accepted); `--digest` gives the fragments of those enzymes together, largest first.

<a id="chapter-15"></a>

# Chapter 15: Cas9 and Cas12a guides

<a id="c15-s1"></a>

## 1. What the Spacer Finder does

It lists the places in your sequence where a **CRISPR nuclease** can cut, each with its guide (the *spacer*), a simple quality score, and how many **other** places the same guide would match. You choose a guide, and DNAtelier marks it as a feature.

Open it with **Spacer Finder** in a pane's view picker: a pane of its own, which is what the picture shows, and it follows your edits.

![The Spacer Finder after Find guides and Check specificity, with 2 numbered areas](images/spacer_annotated.png)

- **1 · What to look for.**
    - **Nuclease** ([section 2](#c15-s2))
    - **Look in**: *Selection (else the whole sequence)* (default) or *Whole sequence*
    - **Count sites up to**: 1 to 4 mismatches (default 3)
    - **Find guides**
    - Changing the nuclease or *Look in* searches again by itself.
- **2 · The background genome.** `Background genome: none set (Primers > Options), so only this sequence is checked`, or the genome's name, shared with the Primers tool ([chapter 10](#chapter-10)). **Genome options…** opens the Primers options.

<a id="c15-s2"></a>

## 2. The nucleases

| Nuclease | PAM | Guide | Where the PAM is | The cut |
|---|---|---|---|---|
| **SpCas9 (NGG, 20 nt)** | `NGG` | 20 nt | after the guide (3′) | 3 bp from the PAM, inside the guide; both strands at the same place (blunt) |
| **SaCas9 (NNGRRT, 21 nt)** | `NNGRRT` | 21 nt | after the guide | 3 bp from the PAM, blunt |
| **Cas12a (TTTV, 23 nt)** | `TTTV` | 23 nt | before the guide (5′) | staggered: one strand after base 18 of the guide, the other after base 23 (a 5-base 5′ overhang, away from the PAM) |

- The PAM is matched with IUPAC codes (`N`, `R`, `V`). Both strands are always searched.
- The list is fixed: there is no custom PAM and no guide-length box.

<a id="c15-s3"></a>

## 3. Where it looks

- With a **selection**, only the selection; with none, the whole sequence (up to 2,000,000 bp: beyond that, select a region first). Sites across the origin of a circular sequence are found.
- Stretches with `N` or an ambiguity code give no guide, and the status line says how many bases were skipped.

<a id="c15-s4"></a>

## 4. The guides table

- **Position**: 1-based start–end, the PAM included (a site across the origin has its end below its start).
- **Strand**: → or ←.
- **PAM and guide 5′→3′**: `guide PAM` for the two Cas9s, `PAM guide` for Cas12a.
- **Cuts after base**: the cut position on the top strand.
- **GC**: percent of the guide.
- **Score**: 0 to 100, a **checklist, not a prediction of activity**. It loses points for extreme GC, `TTTT` in the guide (it stops transcription from a U6 promoter) and runs of 5 or more identical bases; hover a cell for the notes. 70 or more passes.
- **Here**: how many *other* sites in this sequence match the guide with 0, 1, 2, 3 mismatches (up to *Count sites up to*), written `0/1/2/3`. The guide's own site is not counted. `–` means not checked yet.
- **Genome**: the same in the background genome. With no genome the header says `Genome (no reference)` and the column stays empty. Mismatches are counted in the guide only; the PAM must fit exactly.
- **Verdict**: ✓ ok, **?** warning, ✗ problem, **·** information.
    - ✗ another **perfect** site in this sequence, more than one perfect site in the genome, or a site with **1 mismatch away from the PAM**
    - **?** a site with 1 or 2 mismatches here or in the genome, a place next to an `N` that could be another site, or a score under 70
    - ✓ no other site up to 2 mismatches; sites with 3 or 4 mismatches are counted but do not change the verdict
- **Order**: first by score, at most the **best 300**. After a specificity check: ✓ before **?** before ✗. Click a title to sort.
- **Click a row** to select the site on the sequence, scroll every view to it and draw the cut.

<a id="c15-s5"></a>

## 5. Checking specificity

- **Where it looks**: the **whole** open sequence (not only the selection) and the **background genome**, both strands, across the origin.
- **Automatically**: when a background genome is set, the first **100** guides are checked right after *Find guides*, in the background, with a progress bar and **Cancel check**.
- **Check specificity**: checks **all** the listed guides (up to 300), here and in the genome if one is set. This is the only check when there is no genome. When done: `77 of 92 guides have no other site up to 2 mismatches.`
- The genome is chosen in **Primers > Options** ([chapter 10](#chapter-10)), the same as the toolbar's **Background genome** box.

<a id="c15-s6"></a>

## 6. Use a guide

- Select one or more rows (with none selected, the current row), then **Add selected as feature**, or right-click > **Add as feature** / **Add selected as features (N)**.
- It adds a `misc_feature` over the guide and its PAM, on the right strand, labelled `gRNA <first 8 bases>`, with a note giving the guide, PAM and cut.
- It is one undo step, and the first new feature is selected. It changes no base, so the DNA lock does not matter ([chapter 3](#chapter-3)).
- The tool does **not** make primers or oligos from a guide: right-click the table for **Copy Rows** and use the New Primer dialog ([chapter 10](#chapter-10)).

<a id="c15-s7"></a>

## 7. From the command line

`DNAtelier-cli guides FILE.gb [--nuclease SpCas9|SaCas9|Cas12a] [--region START..END] [--max-mm N] [--top N] [--no-genome]`

- `--nuclease`: default SpCas9. `--region`: 1-based, inclusive; START > END goes through the origin of a circular file. `--max-mm` (default 3, from 1 to 4), `--top` (default 300) and `--no-genome` as in the window.
- The answer lists the `guides` with their `rank`, position, `guide`, `pam`, `gc`, `score`, `cut`, other sites here and in the genome, `mark` and `verdict`, and `caps` (warnings). The command line checks **every** listed guide (no limit of 100).

<a id="chapter-16"></a>

# Chapter 16: Local Align and multiple alignment

<a id="c16-s1"></a>

## 1. Local Align

Open it with **Local Align** in a pane's view picker, or with **Ctrl+Shift+B**, which opens the same pane. **Tools > Align Clipboard…** does it on the DNA you just copied.

![Local Align after a query of two pieces, the second one inverted, with 2 numbered areas](images/local_align_annotated.png)

- **1 · The query.** Paste bases or FASTA (the first record is used; spaces, digits and `-` are dropped; U becomes T). Up to **200,000 bp**, at least 4. **Paste from clipboard**, **Clear**, and a live length.
- **2 · The hits**, in **query order**, at most **30** (a weaker one may be left out; the status says so).
    - **Strand**: `forward`, or `↺ reverse complement (inverted)` (a purple row).
    - **Identity**, **Score**, **Differences** (`2 mismatches, 0 ins, 1 del`).
    - **Before this piece** says how it follows the last: `contiguous`, `insertion in the query`, `deletion from the query`, `unmatched query in place of template`, `inversion breakpoint (strand changes)`, `template jumps back (duplication or pieces out of order)`.
    - A line above the table sums it up. **Copy results**, **Clear hits**.
- **Click a row** to select that piece on the sequence. The Alignment view opens and frames the pieces, with a **Query hits** row per alignment (labels like `#1 → 99.6 %`, `#2 ↺ 97.0 %`); click a bar or label to pick the same row in the table. Any edit of the sequence clears the hits.
- Local Align treats the sequence as **linear**: a piece across the origin of a circular file is shown wrapped, but gaps across it are not.

### Compare with a second sequence

- Fill box B and press **Align**: `A N bp, B M bp: P % identity over W columns`, drawn in the *Alignment* tab.
- The **Dot plot** tab lists the stretches both share: **Shared ≥**, **Mismatches**, **Plot window**, **Find**. Blue dots: direct; red: inverted. Putting the **same sequence in both boxes finds its repeats.**

### A folder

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
- **Built-in aligner**: every sequence is laid out on the first one (the reference), up to 200,000 bp each. Stretches that moved, are inverted or are copied are found at any distance; a strip under a row marks them (**moved** orange, **inverted** red, **duplicate** blue, **unmatched** grey), and a **synteny plot** above the alignment draws each sequence as a bar, its blocks coloured by the stretch of the reference they match. Hover a block to follow it row by row; click it to see it in the alignment. For a reference-free alignment use MAFFT or Clustal Omega: the Terminal view's *Multiple alignment* pipeline (WSL on Windows).
- Demo: `demo/pBAD30_eilR.gb` with `demo/pFG051_Chlor.gb`.

<a id="c16-s3"></a>

## 3. From the command line

- `DNAtelier-cli align PLASMID.gb QUERY`: `QUERY` is bases or a file. JSON `summary` and up to 30 `pieces[]` with position, strand, identity and differences.
- `DNAtelier-cli msa A.gb B.gb [...] [--out ALIGNED.fa]`, or one multi-record file: `width`, `consensus`, and for each sequence its identity and `blocks` (in place, moved, inverted, duplicate, unmatched). It never overwrites a file.
- `DNAtelier-cli repeats A.gb [B.gb]`: the Dot plot's engine, the stretches shared inside one sequence or between two. Unlike the window, it also matches through the origin.

<a id="chapter-17"></a>

# Chapter 17: ORFs, recoding and codon usage

<a id="c17-s1"></a>

## 1. Detect ORFs

Open it with **Detect ORFs** in a pane's view picker: a pane that follows your edits, which is what the picture shows.

![Detect ORFs on the demo plasmid, 4 numbered areas](images/orfs_annotated.png)

- **1 · Minimum length**: 10 to 5000 amino acids (default **100**), the stop not counted. The table reloads about 0.3 s after a change.
- **2 · The table.**
    - **Annotation**: `predicted`, or `→ Ampicilin (annotated)` when a CDS on the same strand already has the same stop. Click the name to select that feature.
    - Click a *predicted* row to select the ORF and scroll to its start.
- **3 · Add selected as CDS features**: adds a `CDS` for each selected row not yet annotated, labelled `ORF N aa`, with `codon_start` 1. The window stays open.
- **4 · Find in translations**: a protein motif such as `MKKL`, searched in the translation of every CDS and every listed ORF that is not annotated. Click a hit to select its codons.
- **What it finds**: ORFs on **both strands**, all 3 frames, `ATG` to a stop by default (the **genetic code** and **Allow alternative start codons** come from Settings). Only the **longest ORF** after each stop is listed. On a **circular** sequence ORFs across the origin are found; one that runs off the end of a **linear** sequence is not.

<a id="c17-s2"></a>

## 2. Recode a gene, or move it to another genetic code

One tool, **Tools > Recode CDS…**, works on the **selected CDS**. Right-clicking a CDS — in the Features table,
on the map or on the sequence — offers the same **Recode CDS…**.

### Recode CDS

![The Recode dialog, with 5 numbered areas](images/recode_annotated.png)

- **1 · Genetic code** and **Codon usage table** (the one in use is the default), then **Method**:
    - **Frequency matched** (default): each codon is picked in proportion to the table, so no long run of the best codon.
    - **Highest frequency**: always the most used codon.
- The codons are chosen under the target genetic code, so the protein stays the same (a TGA read as Trp under code 4 is written TGG for the standard code). A codon the target reads as a stop is never used inside the gene.
- **2 · Avoid sites**: tick restriction enzymes whose sites must not appear in the recoded gene.
- **3 · The rules**:
    - ☑ **Keep GC between** 35 % and 65 % **in every** 50 bases
    - **No run of more than** 5 identical bases
    - ☑ **No internal ribosome binding site** (`AGGAGG`)
- **4 · The report**: how many codons changed, the GC before and after, and whether the protein is identical. Rules that could not be met are listed; a stop gained inside the gene is shown in red.
- **5 · Apply**: writes the new bases over the CDS and sets its `/transl_table` (`Ctrl+Z` undoes it).
- **It refuses** a CDS that is not a whole number of codons, has bases other than `ACGT`, or is a **join**. A codon with a `/transl_except` is kept as written and reported.
- With no codon usage table yet, it says so and stops (see [section 4](#c11-s4)).

<a id="c17-s3"></a>

## 3. Good to know

- **Detect ORFs** has no options of its own: its Settings page leads to the genetic code. The **Protein** page has its own: the **Letters** (one or three), the sources **Domains…** uses (UniProt, Pfam) and the contact email address of **Find Similar Proteins…** ([chapter 11](#c11-s2)); it also leads to the genetic code.
- The code is **not saved in a GenBank file**: open a file made for a special code with that code selected (a CDS with `/transl_table` is fine).
- **CDS across the origin** of a circular sequence: an ORF there is translated only up to the origin and is never shown as annotated; the Protein view treats such a CDS as linear.

<a id="c17-s4"></a>

## 4. From the command line

- `DNAtelier-cli codon check|run PLASMID TARGETS.csv`. `TARGETS.csv` has two columns, `id,feature`; the feature is a CDS name or `#INDEX`. **`check`** writes nothing; **`run`** writes one `<id>.gb` per row, `primers.csv`, `report.jsonl` and `settings.json` in a new folder (`--out`).
- The main flags are `--usage` (a table name or a CSV file; default: the one chosen in DNAtelier), `--method`, `--avoid` (a comma list of enzymes), `--gc-low`, `--gc-high`, `--max-run`, `--no-rbs` and `--seed` / `--tries`. The CDS's own genetic code is used, as in the window.
- `DNAtelier-cli search PLASMID QUERY --protein`: the protein motif search of the search bar.

<a id="chapter-18"></a>

# Chapter 18: Detect Features and Plasmid Checkup

<a id="c18-s1"></a>

## 1. Find the features a file lacks

**Detect Features** in a pane's view picker, or `Ctrl+Shift+A`, looks for known parts (promoters, terminators, origins, tags, resistance genes…) in your sequence and lists the ones that are not annotated yet.

![The Detect Common Features window with 3 numbered areas](images/detect_annotated.png)

- **1 · The sequence.** Click a row on the right and the bases it would annotate are selected here.
- **2 · The results.** One row per hit, with a box to tick:
    - **Name**, **Type**, **Location** (`start–end →` or `←`)
    - **Identity** (% of identical bases; a coding part may also match as a protein)
    - **Strength** (where the source gives one)
    - **Source** (which database the part came from)
    - **Found by**: `DNAtelier`, `pLannotate` or both
    - **In the file**: `new`, `annotated`, `annotated the other way` (the file has it on the opposite strand), or `annotated differently (name)` (the file has a feature on the same bases, under another name or type: an *update*)
    - Click a title to filter or sort.
- **3 · Add ticked features.** Adds the ticked rows to your sequence, as one undo step (the additions, the updates and the features turned round together). Each gets a `/note` saying where it came from (`detected: 100 % identity to …`). An *update* row replaces the file's feature with the part: its type, place, name and notes; your colours and genetic code (`/transl_table`, for a CDS) stay, and so does your reading frame (`/codon_start`) when the part starts on the same base on the same strand. Your old label and notes are kept in one more `/note`, `Replaced <old label>: <notes>`.
- **Settings…**, in the pane's cog, opens the page of this tool: the minimum DNA and protein identity, the shortest part, and pLannotate on or off.

What is ticked at the start: every **new** hit (except a pLannotate *fragment*, a part of a feature, which is listed and left for you to tick), a hit found **the other way round** for a CDS, promoter, RBS or primer binding site (adding it turns your feature around), and an **update** that is sure: the part lies on exactly your feature's bases and matches its sequence exactly (100 % DNA identity, not a protein match, not a pLannotate fragment), and your name is not one the Plasmid Checkup already reads (your `AmpR` is not turned into `bla`). An update on bases that only mostly coincide is listed and left unticked. When several hits lie on the same feature of your file (the library's and pLannotate's, or an exact and a looser one), only the best is ticked: the one on exactly its bases, then the one sharing most of them, then the Features Database's; if you tick several, the best is applied and the others skipped. Terminators, origins and `misc` types are listed but left unticked, as they are often a judgement.

Two engines work together:

- **DNAtelier's own search** in the Features Database ([section 5](#c9-s5)): offline, both strands, through the origin, in a moment. Coding parts are also searched as protein, with the genetic code of the toolbar.
- **pLannotate** (optional; Barrick lab, *Nucleic Acids Res* 2021): a separate program with bigger databases, installed once ([Setting up the Optional tools](#optional-tools)). If it is missing or fails, only DNAtelier's own search is used.

Detecting needs no network.

**Related tools in the Tools menu**

- **Detect ORFs…**: open reading frames ([chapter 17](#chapter-17)).
- **Plasmid Checkup (expression of each CDS)…**: should each gene be expressed? ([below](#c18-s2)).

<a id="c18-s2"></a>

## 2. Plasmid Checkup

**Plasmid Checkup**, in the *Tools* group of a pane's view picker (marked **WIP**: its verdicts may change), traces the transcription units of a construct and says, for each CDS, whether it should be expressed. It opens in a tab of its own, never in a pane of another view's tab (its picker entry is marked *Opens in its own tab*; choosing it again, or from a key, shows that tab): the checkup takes 60 % of the width, with the map above the sequence in the other 40 %. A project saved with a checkup pane inside another tab opens as it was saved. It runs nothing when it opens: press **Run Checkup**. It is a check of the *design*, not of expression levels: terminators leak, and predicted elements are only motifs.

- **The verdict of a CDS**, one per host:
    - *Expressed*: a promoter upstream on its strand, no terminator in between, and the signals its host needs.
    - *Likely*: it relies on a doubt, such as a weak Kozak context or an upstream ATG.
    - *Unlikely*: no RBS, the transcription start after the RBS, no polyA signal, no start or stop codon, or a stop codon inside.
    - *Not expressed*: no promoter upstream on its strand, a terminator before it or inside it, or a Pol III promoter.
- **The reasons of a CDS** are listed most important first: what decided the verdict, then the doubts (a weak Kozak context, an upstream ATG), then the notes (codon adaptation, distance from the promoter). What is true of a whole unit, what its promoter needs (an inducer, T7 RNA polymerase) and how it ends, is said once, on the unit's row, not repeated on each CDS.
- **The hosts.** *Bacteria* is always judged; *Animal cells* (mammals, insects, worms), *Yeast / fungi* and *Plant cells* too, each when the plasmid has a promoter of that cell. The promoter's **name** says which (a table built from the names of pLannotate's database: CMV, EF-1α, hPGK, polyhedrin, ADH1, GAL1, CaMV 35S, NOS, U6…; a promoter nobody knows is taken as bacterial). Each cell has its own rules: bacteria need an RBS and end at an intrinsic terminator; animal and plant cells a Kozak context and a polyA signal (plant: a terminator such as NOS too); yeast an A-rich context (approximate) and a terminator such as CYC1 or ADH1. A terminator ends only the units of its own cell; a polyA signal ends any eukaryotic one.
- **Second CDS and upstream ATG.** In a eukaryotic mRNA the ribosome mostly translates the first CDS: a second one with no IRES between (or a 2A peptide) is *Unlikely*. An ATG before the first CDS, in its 5' UTR, whose Kozak context is adequate or strong makes it *Likely* with a note (in or out of frame); a weak one is skipped over. This is an approximation, not a model of initiation. Introns and the WPRE are not checked.
- **pLannotate.** When [pLannotate](#c18-s1) is installed (the same one as Detect Features), phase 1 lists its features with the Features Database's (setting *Also search with pLannotate*, on by default; needs *Use library parts*). A pLannotate *fragment* applied to the copy starts and ends nothing, is no origin for the checks on origins, is no gene, and is reported as a *partial* part. Without pLannotate the checkup says so and goes on.
- **2A peptides.** A CDS followed by a 2A peptide (T2A, P2A, E2A, F2A) needs no stop, one that follows it needs no start: the two are one protein with one verdict, and the 2A is not judged as a gene.
- **The summary line** of phase 3 counts the CDSs by their verdict in the cell where each fares best, and the transcription units.
- **Transcription units.** A unit runs from a promoter to the first terminator downstream on the same strand. One tree lists the units (in bold: *promoter → what ends it*), each with the CDSs it carries and one verdict column per host, then the CDSs no unit reaches (*Not transcribed*). The verdict is always written out; its colour only repeats it. Hover a verdict, or a CDS's name or notes, for the reasons in every host; hover a column header for what it holds. Select a row (or move with the arrow keys) to select it in the file's views; **Ctrl+C** copies the row.
- **How the copy is drawn.** While a checkup runs, the map and the sequence beside it draw the working copy as *temporary* features (not saved, not in the table or the History): the rows you have ticked in the open phase, what the phases applied, and, once the verdicts are in, the units (a thin line over the promoter and a **T bar** where a terminator stops it). They disappear when the pane is hidden, closed or cancelled.
- **Replication origins.** A table names each origin, its usual copy number and what it needs; its remarks (no bacterial origin, two of the same incompatibility group) are among the plasmid checks.
- **Empty tables** say why they are empty (no origin, no selection gene recognised, nothing found to add); pLannotate can take a moment in phase 1, behind a busy dialog.
- **Plasmid checks** (phase 4). A short list under the title *Plasmid checks* with the number of warnings and notes: warnings first, in bold, then notes (infos); each can only point out something, none changes a verdict. Hidden when there is none:
    - *Selection genes* (a gene that lets you keep the plasmid in a cell: an antibiotic resistance, or an auxotrophy gene in yeast) are recognised only from a curated list of gene names and aliases in the label or gene (AmpR, bla, KanR, KmR, NeoR, CmR, tetA / tet(A), HygR, PuroR, URA3, LEU2…, also a misspelled label like "Ampicilin") and of product names in the product ("beta-lactamase", "aminoglycoside phosphotransferase", "chloramphenicol acetyl transferase"…, with or without a space or hyphen inside a word like "acetyl transferase"). A note, a drug's name ("kanamycin resistance", "Ampicillin") or the word "resistance" never makes one, and repressors such as TetR and look-alikes are not: an unusual resistance gene needs its label or product to name it, or the plasmid gets the "no selection gene recognised" warning. A gene counts in a cell only where it is *Expressed* or *Likely* there; an auxotrophy gene only in a yeast the plasmid has a promoter for. A plasmid with a bacterial origin and no selection gene *recognised* for bacteria gets a warning (the checkup can miss a gene it does not know); no selection gene for an animal, yeast or plant cell is only an info (fine for transient expression); several genes selecting in one cell are named in an info.
    - *Interference notes*: a transcript running through a replication origin of its strand, over genes of the other strand (antisense; one note per unit, listing them), or out of a terminator not shown to be intrinsic into a promoter or gene within 3,000 bp with no other terminator in between (read-through is possible).
    - The remarks on the origins (no bacterial origin, two of one group, different groups) are listed here too.
    - **Annotations are trusted:** a part the file annotates is taken as the file says, and a mutation inside an annotated part (a dead promoter, a catalytic residue changed) is not checked.
- **Origins and selection genes.** Phase 4 also holds a table of the replication origins and a table of the selection genes with their verdict in each cell.
- **Run Checkup and the phases.** **Run Checkup** starts a *temporary copy* of the file (bases and features, in memory); the file itself is not changed until **Add to Document**. The phases appear one at a time, each a box in a scrolling column, and each reads only what the one before accepted:
    - **1 Annotate**: what Detect Features' parts and pLannotate find, on every type of feature, as a table of rows to tick (the same table as Detect Features: *New*, *annotated the other way*, and *annotated differently* rows, which replace the file's feature on the same bases by the part's type, place and name and keep your old name and notes in a note, with your genetic code and colours, and your reading frame when the part starts on the same base; ticked at the start only on an exact match, one hit at most per feature; a pLannotate fragment is never ticked at the start). A hit lying inside a feature you already have, or on the same bases as one of its promoters, terminators, RBS or origins, is listed but not ticked. **Apply Ticked and Continue** writes the ticked rows into the copy.
    - **2 Find Elements**: the promoters, terminators and RBS the motifs find in the copy as phase 1 left it (an RBS only where a bacterial unit reaches a CDS that has none), all ticked; untick what you do not believe (an RBS is predicted for a promoter: unticking the promoter unticks its RBS too). They become ordinary features of the copy, noted as predicted. **Apply Ticked and Continue** goes on.
    - **3 Verdicts** and **4 Plasmid checks, origins and selection genes** appear by themselves after phase 2: they read the copy only, so a part you did not accept does not exist for them.
    A confirmed phase folds to one line saying what it applied (**▸** shows its table again, read-only). **Run Checkup** pressed again starts over. The pane does not refresh by itself when you edit the file. If you change file, record or file tab, or use **View > Reset View Tabs**, while a checkup runs, it asks *Cancel the Plasmid Checkup?* (Yes throws the copy away; the file was never changed). If a phase fails, the pane goes back to its start, the error is shown, and **Run Checkup** starts again.
- **Add to Document** (phase 4) writes everything accepted in phases 1 and 2 (and, if you tick *Also add each transcription unit as an mRNA feature*, the units) to the file as **one step of Undo**. Nothing changes in the file before. The button is grey when nothing was accepted (unless the units box is ticked and there are units). If you then Undo the step, the note says so: press **Run Checkup** to run again.
- **Settings…** opens the page of this tool. From the command line: `checkup` ([chapter 21](#chapter-21)).

<a id="c18-s3"></a>

## 3. From the command line

- `DNAtelier-cli annotate FILE.gb [--no-plannotate] [--add NEW.gb]`: the hits as JSON. `--add` writes a copy with the new features (the reversed ones turned round), never over an existing file.
- `DNAtelier-cli checkup FILE.gb [--no-predict] [--no-library] [--no-plannotate]`: `hosts`, `cds[]` (`verdict`, `best_host`, `reasons` most important first, and per host the same keys whether or not a unit reaches the CDS: `verdict`, `unit` (its place in `units[]`), `promoter`, `terminator`, `ending`, `ending_detail`, `rbs`, `reasons`), `units[]` (promoter, terminator, `ending`, `ending_detail`, `notes`: what the promoter needs, said once here, the CDSs it carries), `elements[]` and `origins[]` and `checks[]` (the plasmid checks, warnings first: `severity`, `text` and, for one that points at a place, 1-based `start` and `end`) and `phases[]` (the proposals of phase 1, Annotate, and phase 2, Find Elements, each with `applied`: whether the defaults wrote it to the copy the verdicts read), the same verdicts the panel shows. `--no-predict` leaves out the motif predictions and `--no-library` the parts library.

Values given here are for that run only.

<a id="chapter-19"></a>

# Chapter 19: Synthesis

<a id="c19-s1"></a>

## 1. Test Synthesis

Right-click selected bases > **Test Synthesis…**, or **Synthesis** in a pane's view picker (Tools). It is a scratch sequence: your files are not changed.

![The Synthesis tab, with 2 numbered areas](images/synthesis_annotated.png)

- **1 · Synthesis Success Calculator** (Halper, Hossain and Salis, 2020; a random forest). It runs on this computer and sends nothing. It predicts whether a company will make the fragment quickly, from its size, GC, longest repeat, hairpins and Tm; the table lists the measures, and hovering a row marks where it was counted. **Run** / **Cancel**. It needs ViennaRNA: **Install ViennaRNA…** appears when it is missing (a download of 2 to 14 MB from pypi.org; nothing of your sequence is sent). The sequence is read as a straight, linear piece.
- **2 · The IDT complexity screen.** Needs your own IDT API account (username, password, client id, client secret). It sends the bases and your login to idtdna.com **only** when you press **Check with IDT** and confirm. **Remember these in …** keeps the login in your system's store; **Forget my login** removes it. This part has not been checked against the live IDT service.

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

![The Import from NCBI dialog with 3 numbered areas](images/ncbi_annotated.png)

- **1 · Search box.** An accession (`NC_000913.3`, `U00096.3`, `P69905`) or words (`pUC19 cloning vector`). **🌐 Search** lists up to 25 records.
- **2 · Save as file…** Writes the record to a file without opening it. (**Open** opens it as an unsaved file.)
- **3 · NCBI API key.** Optional: 10 requests a second instead of 3.

Good to know:

- Only your search words (or accession) are sent to NCBI. Nothing else leaves your computer.

<a id="c20-s2"></a>

## 2. The Terminal

Everything external DNAtelier runs (mapping, assembly, multiple alignment) goes through the **Terminal** view, so you see, copy or change every command. Pick *Terminal* under *Tools* in a pane's view picker, then choose the recipe you want: *Align reads* maps a set of reads onto a sequence. It is marked WIP. On Windows it runs in WSL; elsewhere in bash. Each Terminal pane has its own session.

- **Layout.** The pipelines are on the left, a bash session on the right. In the session, `$REF` is this file as FASTA (all its records, as on screen, rewritten before each command) and `$DOC` is its file. `Up` / `Down` recall earlier commands; **Stop** ends the running command and every program it started; **+ file** inserts a quoted path.
- **`open <file>`** brings a result back: a BAM, VCF, GFF or BED becomes a track of the Alignment view (opened in a view tab of its own when there is none); an aligned FASTA fills the Multiple alignment tab of Local Align (`open --msa` forces it); a FASTA or GenBank file opens as a new file; anything else (an HTML report) opens in your browser.
- **The pipelines** are forms with a *Preset* for the common cases and the options under *Advanced*:
    - **Align reads**: clean the reads (fastp for short reads, filtlong for long ones), map with bwa mem or minimap2, then a sorted, indexed BAM opened as a track on the file mapped against (this one, another open one, or a FASTA / GenBank file).
    - **Assemble (Unicycler or Flye)**: Illumina, Nanopore or hybrid; the same cleanup, then Unicycler (Illumina only, hybrid) or Flye (*Nanopore only*), then QUAST; the contigs open as a new file. *Assembler* under *Advanced* picks the other one.
    - **Multiple alignment**: MAFFT (auto or L-INS-i) or Clustal Omega, on this file's records and any files you add.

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

The install window (from **Help > Run Setup Again…** or the **Install pLannotate…** button of Detect Features) is not modal: **Hide** (or Esc, or the ✕) puts it away and the install goes on, with a pill in the status bar that says how long it has run. **Stop** is what ends it. When it ends, the state of the tools is read again, and a hidden window comes back when you click the pill ("Done, click to see", in red when it failed).

<a id="c20-s3"></a>

## 3. From the command line

- `DNAtelier-cli ncbi search|get QUERY [--db nuccore|protein] [--limit N] [--out FILE]`: **uses the network** (so do `hub get`, `structure`, `match` and `domains`). Say which words it will send before sending them.
- `DNAtelier-cli wsltools status|install`: the optional tools that run beside DNAtelier. `install` downloads several hundred megabytes, so run it only when asked.

<a id="chapter-21"></a>

# Chapter 21: The command line and agents

<a id="c21-s1"></a>

## 1. What it is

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
- **Inputs are never overwritten.** Outputs go to a new folder, or a new file: a name that exists is refused.
- **Do not invent what the user did not say.** If a request leaves out something the command needs (which CDS, which mutation, which scale), ask. The settings the user did not choose stay at their defaults; when a result is poor, say so and propose a change.

<a id="c21-s3"></a>

## 3. The commands

**Two kinds.**
- **Batches** (a table in, files out): `kld`, `pcr`, `recombineering`, `codon`, `gibson`. Each has `check` then `run`.
- **Analyses** (read-only, one JSON answer): everything else except the file commands. They write nothing unless you pass an output option (`--out`, `--add`, `--apply`, `--write`).

| Command | What it does | In the window | Chapter |
|---|---|---|---|
| `skills` | the recipes | | |
| `inspect`, `feature`, `region` | features, one feature's bases and protein, a stretch of bases | the sequence and features views | 6, 9 |
| `kld` | primers and edited plasmids for a table of HGVS mutations | Assembly > KLD | 13 |
| `pcr` | primer pairs for a table of targets | PCR tab | 12 |
| `recombineering` | lambda Red: primers with homology tails, and the recombinant genome | Assembly > Recombineering | 13 |
| `gibson` | Gibson / HiFi assembly of a table of fragments | Assembly > Gibson | 13 |
| `codon` | recode CDS for a codon usage table | Recode CDS… | 17 |
| `sites` | restriction sites, and the fragments of a digest | Digest, Display panel | 14 |
| `guides` | Cas9 / Cas12a guides, ranked, with off-target counts | Spacer Finder | 15 |
| `search` | DNA (IUPAC), protein motif or name | the search bar | 4 |
| `repeats` | direct and inverted repeats, of one file or two | Local Align > Dot plot | 16 |
| `align` | where a query matches the plasmid | Local Align | 16 |
| `msa` | multiple alignment, identity, consensus | Local Align > Multiple alignment | 16 |
| `variants` | where a BAM's reads differ from the plasmid | Alignment view | 8 |
| `annotate` | find known parts | Detect Common Features | 18 |
| `checkup` | for each CDS, should it be expressed? | Plasmid Checkup | 18 |
| `synthesis` | will a company make this fragment quickly? | Test Synthesis | 19 |
| `recap`, `print`, `track-features`, `signal-regions`, `hub` | tracks: recap, image, copy to features, regions above a threshold, hubs | Alignment view | 8 |
| `export` | write genbank, fasta, gff3, bed, tbl or proteins | Export menu | 2, 9 |
| `order` | a primer table as an IDT plate or a plain list | Primer Database | 10, 12 |
| `split`, `merge` | one file per record, or join into one | | 2 |
| `structure` | a CDS's 3D structure as a PDB file, with what the database says about it | 3D Structure… | 11 |
| `match` | the UniProt entry with exactly a CDS's protein; `--write` saves a copy with it as a cross-reference; `--similar` lists the most similar Swiss-Prot proteins instead | Match to UniProt, Find Similar Proteins… | 11 |
| `domains` | the UniProt and Pfam domains of a CDS's protein, on its amino acids and its bases; `--write` saves a copy with them as features | Domains… | 11 |
| `ncbi` | search NCBI, or fetch one record | Import from NCBI | 20 |
| `wsltools` | status and install of pLannotate and the Terminal's tools | Run Setup Again | 20 |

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
| `Shift`+click (3D view) | Extend the residue selection; on a partner chain or a ligand, add it to the 3D-only selection |
| `S`, `L`, `E`, `M` (3D view) | Side chains, Labels, By element, Measure |
| `F` or `Home` (3D view) | Fit the structure in the view |
| `Esc` (3D view, Complex section) | Clear the 3D-only selection (partner chains, ligands) |
| Right-click a CDS | Show in Protein View, Copy Translation, Show Translation |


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
- **`checkup PLASMID.gb [--min-promoter N] [--min-stem N] [--rbs-reach N] [--no-predict] [--no-library] [--no-plannotate]`**: the Plasmid Checkup of [chapter 9](#chapter-9); each flag is the setting of Tools > Settings > Plasmid Checkup, for that run.

<a id="ac-s3"></a>

## 3. Files, records and the network

- **`inspect`, `feature`, `region`**: [chapter 9, section 8](#c9-s8).
- **`export FILE FORMAT NEW_FILE`**: `genbank` (a .dna file's primers kept as `primer_bind` features), `fasta` (`[topology=circular]` in the header for a circle), `gff3`, `bed` (0-based starts), `tbl`, `proteins` (final stop removed, each CDS's own table). The new file must not exist.
- **`order`**: [chapter 12, section 3](#c12-s3). Ask the user for the scale and purification; do not assume.
- **Files of several records**: write **`FILE#NAME`** wherever a command takes a file (`inspect "genome.gb#NC_002506"`). A bare name is refused with the list of names (`inspect` alone answers every record). `msa` takes such a file whole. **`split FILE [--out NEW_FOLDER]`** writes one file per record; **`merge A B … --out NEW_FILE [--names X,Y,Z]`** joins. Never cut a file by hand with `sed`.
- **`ncbi search WORDS [--db nuccore|protein] [--limit N]`** and **`ncbi get ACCESSION --out NEW_FILE [--db …] [--allow-large]`**. Tell the user which words `ncbi` sends before the first call (what leaves the computer, and the size limits: [chapter 20, section 1](#c20-s1)). A gene name often lists whole genomes first, so show the list and ask which record. `--allow-large` is needed over 20 million bases: ask first.
- **`hub list|get SOURCE`**: [chapter 8, section 10](#c8-s10). `hub list` first says how many files; `hub get` downloads a remote hub's files.
- **`wsltools status`** and **`wsltools install [--only plannotate|terminal]`**: `install` downloads several hundred MB into the user's WSL home and never installs WSL itself. **Only when the user asks.**
- **`structure FILE --cds NAME --out FOLDER [--source auto|pdb|alphafold|esmfold] [--accession P12345] [--pdb 1BTL]`** and **`match FILE --cds NAME | --all [--pick ACCESSION] [--write NEW_FILE]`**, or **`match FILE --cds NAME --similar [--email ADDRESS]`**: [chapter 11, section 6](#c11-s6). `structure` sends the protein sequence to RCSB PDB or the ESM Atlas for the `pdb`, `esmfold` and `auto` sources (an accession only, for `alphafold`; nothing when the cache answers): tell the user before the first call, and do not use them on a confidential protein without asking. `match` sends only checksums, except with `--similar`: that sends the protein sequence and a contact email address to EMBL-EBI's BLAST service (tell the user first, and ask which address to use: never invent one). A `choose` answer, or a `similar` table, lists candidates: show them and ask, never pick one yourself.
- **`domains FILE --cds NAME [--accession P12345] [--no-uniprot] [--no-pfam] [--write NEW_FILE]`**: [chapter 11, section 6](#c11-s6). It sends only a UniProt accession (to UniProt and InterPro), or the checksum of the protein to find it first; an ambiguous match gives no domains until `--accession`: ask the user which entry.
- Commands that use the network: `ncbi`, `hub get`, `structure`, `match`, `domains`, `wsltools install`. Nothing else does.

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

- **`settings`**: each value with its source, `min` and `max` ([chapter 5, section 4](#c5-s4)).
- **`warnings`**: the top-level ones are about settings; each row has its own. Relay both.
- **Error records**: a row that fails is an error record in the JSON and a line on standard error; the rest are processed. Tell the user which rows failed and why, and offer to fix and re-run only those.
- **`ERROR:` on standard error, exit 1**: for you to fix or pass on in plain words. **Never retry blindly.**
- The commands that find places give **1-based** positions, a strand (1 or −1), and an `end` below `start` for a site through the origin of a circle.

<a id="ac-s6"></a>

## 6. Good to know

- **The recipes are tested**: each `## Example` block in `app/agent/skills/<name>.md` is run by the project's tests, and the tests also check that every command has a recipe and a test. If you rely on a recipe's example, it works.
- **Some Settings pages and messages are named differently** in the windows (for instance *Detect Features* in Settings and *Detect Common Features* in the window).
- **Not on the command line**: the Alignment view itself (use `print`), the Protein view and the 3D viewer themselves (`structure`, `match` and `domains` give their data), or any editing of a sequence by hand: the tools that change a file write a **new** one.
- **When something is not covered**, say so: do not invent a flag. `DNAtelier-cli <command> --help` lists the flags of a command.

---

<a id="annex-d"></a>

# Annex D: Every setting

Every choice the Settings window holds, page by page, as **Tools > Settings…** lists them. A page with no
settings of its own says so, and names the page its values come from. The chapter on
[settings](#chapter-5) explains the pages you are most likely to change.

Two boxes are not rows in a table, so they are not listed here: the **codon usage table**
([the genetic code](#c11-s4)) and the **Features Database sources**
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

**Protein** — also uses **Genetic code**. The page has four boxes: the Protein view's **Letters**, the **3D view** ([The 3D view](#c11-3d)), the **Domains** sources and the **Similar proteins** contact address ([chapter 11, section 3](#c11-s3)).

| Setting | Default | Range or choices |
|---|---|---|
| Letters | `One letter (Ala = A)` | One letter (Ala = A), Three letters (Ala) |
| 3D view: style | `Cartoon` | Cartoon, Tube, Lines, Sticks, Ball-and-stick, Spacefill |
| 3D view: colouring | `Confidence` | Confidence, Rainbow, Chain, Secondary structure, B-factor, Property, Hydrophobicity, Size, Charge, Single colour |
| 3D view: single colour | `#7EA6E0` |  |
| 3D view: atoms by element | `on` |  |
| Binding site radius | `5.0` | 1.0 to 15.0 |
| 3D view: atoms before a warning | `30000` | 1000 to 2000000 |
| UniProt domains | `on` |  |
| Pfam domains | `on` |  |
| Contact email address | `` |  |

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

**Spacer Finder** — no options of its own; it uses the background genome of **Primers** (the Tm, GC and hairpin limits are for primers, not guides).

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
| Genetic code | `1 – Standard` | 27 tables, NCBI's plus Syn61 and Syn57 (see [the genetic code](#c11-s4)) |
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
        - Structure File (PDB, mmCIF)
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
    Plasmid Checkup, Terminal — are not in this menu: they open from a pane's view picker (area 10), as a **pane**
    (the Plasmid Checkup in a tab of its own, with the Map and the Sequence beside it (60 | 40), the entries marked with the new-tab icon). Local Align keeps a key of its own, `Ctrl+Shift+B`. Detect Common Features is in the **Feature** menu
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
