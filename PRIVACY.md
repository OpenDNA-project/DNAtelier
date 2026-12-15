# Privacy

DNAtelier is an offline program. **Nothing leaves your computer unless you use one of the network features listed below, and only
what is listed.** There is no analytics, no crash reporting that sends anything by itself, no account and no advertising network.
The one thing that runs by itself is an optional once-a-day check for a new version, which also sends the project one anonymous count: the version
number, nothing else (see the table; one setting turns both off). Your sequence files are never uploaded.

This page describes version 0.9.16 (an early test version), including the Help-menu feedback items, the update check and the file-association question that go with it. If you find the program doing something that is not on this page, please
report it as a bug (see [CONTRIBUTING.md](.github/CONTRIBUTING.md)); if it is a security matter, see [SECURITY.md](.github/SECURITY.md).

## What contacts the internet, and what is sent

| You do this | It connects to | What is sent |
|---|---|---|
| **File > Import from NCBI**, press Search or Open | `eutils.ncbi.nlm.nih.gov` (NCBI) | The words or accession you typed, the name `DNAtelier` (as the tool name and the User-Agent), and, only if you typed it in that window, your NCBI API key. Your IP address is visible to NCBI, as for any website. |
| **3D structure > Get structure**, source *AlphaFold DB* | `alphafold.ebi.ac.uk` (EMBL-EBI) | The UniProt accession only. |
| 3D structure, source *PDB* | `search.rcsb.org` and `files.rcsb.org` (RCSB PDB) | **The protein sequence** (to search for a matching structure), then the PDB code of a hit. |
| 3D structure, source *ESMFold* | `api.esmatlas.com` (the ESM Metagenomic Atlas, run by Meta) | **The protein sequence** (up to 400 amino acids), to be predicted. |
| 3D structure, source *Auto* | In this order: your local cache, AlphaFold DB (only if there is an accession), PDB, ESMFold, stopping at the first that works | As each row above, so the sequence may go to RCSB PDB and to the ESM Atlas. |
| **Protein view > Match to UniProt** (This Protein, or Every CDS of the File), only when you press the button (its tooltip and the progress window say what is sent) | `rest.uniprot.org` (UniProt: UniParc, then UniProtKB) | **The MD5 checksum of the protein** (32 letters and digits), then the UniParc identifier UniProt returns for it. **Not the sequence**: UniParc only searches by checksum. A batch sends them one protein after another with a short pause, and a protein met twice is asked once. Nothing is sent until you press the button. |
| **Protein view > Find Similar Proteins…** (a button of the "no exact match" window and an entry of the **Match to UniProt ▾** menu), only when you press it (its tooltip and the progress window say what is sent) | `www.ebi.ac.uk` (EMBL-EBI's BLAST service, NCBI BLAST run by EBI) | **The protein sequence itself** (a real sequence upload, unlike Match to UniProt), searched with `blastp` against Swiss-Prot, and **a contact email address**, which EBI requires with every search and uses only to reach the sender if a search misbehaves. DNAtelier asks for the address the first time and keeps it in **Settings > Protein**; nothing else about you is sent (the program's name and version, `DNAtelier/<version>`, is the User-Agent). One submission, then a question about every 5 seconds until the answer is ready, then the results; Cancel stops asking. Your IP address is visible to EBI, as for any website. EBI keeps the job and its results for a while on its servers. Nothing is sent until you press the button. |
| **`DNAtelier-cli structure`** (the command line's 3D structure) | The same services as the 3D structure window for its source (default *auto*: cache, AlphaFold DB only with an accession, PDB, ESMFold), also with `--pdb CODE` (RCSB PDB: the code only) | As each row above: the protein sequence for *pdb*, *esmfold* and *auto*, the accession only for *alphafold*. Nothing is sent when the cache already holds the structure. The command line has no confirmation question: it runs when it is run. |
| **Protein view > Domains…** (and **Add Domains as Features**, which sends nothing more), only when you press the button (its tooltip and the progress window say what is sent) | `rest.uniprot.org` (UniProt) and, when Pfam domains are ticked in Settings, `www.ebi.ac.uk/interpro` (InterPro, for Pfam) | **The UniProt accession** in the CDS's `db_xref`. **Not the sequence.** When the CDS has no accession, the exact-match search of Match to UniProt runs first and sends only the MD5 checksum of the protein, as above. The answers are kept 30 days in the `domains\` folder. Nothing is sent until you press the button. |
| **`DNAtelier-cli match`** (the command line's Match to UniProt) | `rest.uniprot.org` | The same as the Protein view: the MD5 checksum of each protein, then the UniParc identifier UniProt returns; not the sequence. |
| **`DNAtelier-cli match --similar`** (the command line's Find Similar Proteins…) | `www.ebi.ac.uk` | The same as the Protein view: the protein sequence of the one CDS named and a contact email address (`--email ADDRESS`, for that run only, or the one saved in Settings > Protein; without one nothing is sent). The command line has no confirmation question: it runs when it is run. |
| **`DNAtelier-cli domains`** (the command line's Domains…) | `rest.uniprot.org`, and `www.ebi.ac.uk/interpro` for Pfam | The same as the Protein view: a UniProt accession (given, or in the file), or first the MD5 checksum of the protein to find it; not the sequence. |
| 3D structure, source *Local command* | Nothing, from DNAtelier | The command you typed runs on your own computer with a temporary FASTA file. What that command does on its own (some predictors download data) is up to it. |
| **Open 3D view in the browser** | Nothing | It opens a local HTML file in your default browser. The page contains the 3Dmol.js viewer and your structure inside itself and loads nothing from the internet. |
| **Tools > Synthesis > Install ViennaRNA…** (only when you press it) | `pypi.org` and `files.pythonhosted.org` (the Python Package Index) | **No sequence.** A request for the ViennaRNA package list, then its file for your Python and system (2 to 14 MB), checked against the checksum PyPI lists, and unpacked into `vendor\viennarna\` in the data folder. The Synthesis Success Calculator itself runs on your computer and sends nothing. |
| **Tools > Synthesis > Check with IDT** (only when you press it, and confirm the question) | `www.idtdna.com` (Integrated DNA Technologies) | **The sequence in the box, and your IDT username, password, client id and client secret** (the login call), exactly as you typed them. Nothing is sent until you confirm. IDT's own privacy terms apply to what it receives. |
| **Tools > Install Mapping Tools** | conda, inside your WSL, downloads bwa, samtools and minimap2 from conda-forge / bioconda | Whatever conda sends. DNAtelier sends nothing itself. Only when you run that command. |
| **Detect Features > Install pLannotate**, **DNAtelier-cli wsltools install**, the installer's optional tools task | conda, inside your WSL, downloads pLannotate, its databases (about 250 MB, from its GitHub release), BLAST+, DIAMOND, Infernal and, with the installer task or `wsltools install`, the Terminal's tools, from conda-forge / bioconda | Whatever conda and GitHub receive. DNAtelier sends nothing itself, and your sequences never leave the computer: pLannotate searches them locally. Only when you ask for the install. |
| Click a link in Help > About, Help > Citations or the welcome window | Your web browser opens it | Nothing from DNAtelier. |
| **Help > Report a Problem / Request a Feature** | Your web browser opens a GitHub "new issue" page | A link that pre-fills the form with the DNAtelier version, your Windows / Python / Qt versions and the last lines of the program's log. **Nothing is sent until you press "Submit" on GitHub**, and you can edit or delete the text first. Before it goes into the link or into the log file, DNA and protein sequences, file names, folder paths and your Windows user name are replaced by placeholders (`<sequence>`, `<file>`, `<path>`, `<user>`). GitHub then knows your account and IP address, as for any issue. |
| **Help > Copy Diagnostics**, **Open Log Folder** | Nothing | The same text goes to your clipboard; the log folder opens in Explorer. |
| **Check for Updates** (Tools menu), and once a day at start-up when *Tools > Settings > Updates* is ticked | `api.github.com` (GitHub) | A request for "the latest release of this repository" with the User-Agent `DNAtelier/<version>`. Your IP address is visible to GitHub; nothing about you or your files is sent. A new exe is downloaded only if you press the button in the update window; it is fetched over HTTPS from GitHub only, checked against the SHA-256 published with the release, and refused if it does not match. |
| The same once-a-day start-up check (same setting, *Tools > Settings > Updates*), not the manual **Check for Updates** | `dnatelier-count.dnatelier.workers.dev` (a counter the project runs on Cloudflare) | **One request with the version number only**: `{"v": "<version>"}`, with the User-Agent `DNAtelier/<version>`. No file, no sequence, no name, no ID. The counter adds 1 to "today, this version" and stores nothing else: no IP address, no log. Cloudflare, which runs it, sees your IP address while it answers, as any host does, and its own privacy terms apply. It is sent even when GitHub cannot be reached, and a failure is silent. Untick the setting to stop it. |
| **Help > Troubleshooting > Self-Test… > Check Online Certificates** (only when you press it) | `search.rcsb.org`, `data.rcsb.org`, `alphafold.ebi.ac.uk`, `rest.uniprot.org`, `www.ebi.ac.uk` and `eutils.ncbi.nlm.nih.gov` | **No sequence, no file, nothing of yours.** One plain request to the root of each address, with the User-Agent `DNAtelier/<version>`, only to test the secure connection and say which fail and why. Your IP address is visible to each, as for any website. |
| The question "Open .gb / .dna / FASTA files with DNAtelier?" (Windows exe only) | Nothing | Only if you answer Yes, it writes the registry entries listed below. |

The 3D structure window tells you, before you press *Get structure*, which service your sequence will go to. A sequence is sent only after you press the
button. If a sequence is confidential (an unpublished protein, for example), use *Local command*, or do not use the PDB / ESMFold / Auto sources: those
services' own privacy terms apply to what you send them.

Everything else works without a connection: editing, features, primers, PCR, Cas9 / Cas12a, digest, assembly, local alignment, protein view (except its Match to UniProt, Find Similar Proteins… and Domains… buttons), search, tracks,
read mapping with local tools.

## What is stored on your computer

DNAtelier keeps its settings and caches in its **data folder**, and a few things in the Windows registry. The program's own folder is left alone (the one exception: when you press Install in the update window, the exe replaces itself).

**Data folder.** `%APPDATA%\DNAtelier\` (usually `C:\Users\<you>\AppData\Roaming\DNAtelier\`), whatever the program file is called
(the downloaded `DNAtelier.exe`, or `python app/main.py` from source: the program names the folder itself). Downloads, the log and
installed tools are in the **local folder** `%LOCALAPPDATA%\DNAtelier\` instead, so they do not travel with a roaming profile (on macOS and
Linux both are one folder). Setting the environment variable `DNATELIER_DATA_DIR` before starting the program puts all of it in that folder.

In the data folder:

| File or folder | What it holds |
|---|---|
| `settings.ini` | Every choice you made: the tool settings (including the PCR conditions and the path of the reference genome you chose), the theme, Open Files in Tabs, whether the welcome window opens at every start, the codon usage table in use, and the contact email address you gave for Find Similar Proteins… (as typed, in plain text). |
| `window.ini` | What the interface remembers: window size and place, side-panel widths, View switches, column widths, the last choices of the search bar and of the image-export and 3D windows (including the text of a *Local command*, if you typed one), the date the welcome window last opened, when the last update check ran and which version you chose to skip, your answer to the file-association question. |
| `recent.ini` | Recently opened file paths, recent background genomes, the Terminal's last commands. |
| `primers.tsv` | Your primer database (name, sequence, note, date added). |
| `parts.tsv` | Your own part library, if you imported parts (the program's built-in library is inside the program). |
| `enzyme_inventory.json`, `genetic_codes\`, `codon_usage\` | The enzymes you marked as in stock, your own genetic codes and codon usage tables. |
| `autosave\` | Recovery copies (below). |

In the local folder:

| Folder | What it holds |
|---|---|
| `logs\` | `dnatelier.log` (3 files of at most 500 KB): start-up lines with versions, warnings and errors, with sequences, file names, paths and user name replaced by placeholders. It stays on your computer; you may attach it to an issue. |
| `ncbi\`, `genomes\` | Records and genomes downloaded from NCBI, so asking again does not download again. |
| `structures\` | Cached 3D structures (named by a hash of the sequence) and the last 3D page written. |
| `domains\` | The answers of UniProt and InterPro for the domains of a protein (named by accession), kept 30 days. |
| `update\` | A new version being downloaded by the update window. |
| `vendor\viennarna\` | ViennaRNA, only if you pressed *Install ViennaRNA…* in the Synthesis tab. Delete the folder to remove it. |

**Not in a file.** The NCBI API key and the IDT login of the Synthesis tab (only if you ticked *Remember these*) are kept in your system's
own store (Windows Credential Manager, macOS Keychain, Linux Secret Service), never in a file. Where there is no such store they stay in
memory until DNAtelier closes. *Forget my login* deletes the IDT login; clearing the key field deletes the NCBI key.

**Windows registry.** The program's settings are not in the registry. **Only if you answer Yes** to the file-association question (or ask for it again later), the exe writes, under
`HKEY_CURRENT_USER\Software\Classes` and `HKEY_CURRENT_USER\Software\RegisteredApplications`, the entries that make "DNAtelier" appear in Windows' "Open with"
list and in Settings > Default apps (no administrator rights; Windows still lets only you choose the default program).

**Recovery copies.** While you edit, a recovery copy is written every minute in DNAtelier's data folder (`autosave/`), as `<file>-<8 hex digits>.autosave.gb` with a small `.src` note of which file it is for; it is deleted when you save or close
normally. A copy whose file no longer exists is deleted after 30 days. (A `.dna` file itself is never written.)

**One copy at a time.** When DNAtelier is already running, a second start (a double-click on a file) passes the file names to it over a local socket (a named pipe on Windows, a socket file on macOS and Linux, open to your user account only), then ends. It never uses the network.

**Next to your own files.** *Map Reads* writes a `<output>_run\` folder
beside the output you chose (the reference, the exact commands and a log). A *Local command* uses a temporary folder named `dnatelier_fold_...` in your
temp folder and removes it afterwards.

## How to delete it

Close DNAtelier first. In the **uninstall** sense there is nothing else: no service, no scheduled task, no start-up entry.

- **Everything in the data folders** (primers, parts, settings, downloads, logs): delete both folders. In PowerShell, for the downloaded exe:

  ```powershell
  Remove-Item -Recurse -Force "$env:APPDATA\DNAtelier", "$env:LOCALAPPDATA\DNAtelier"
  ```

  (from source: `"$env:APPDATA\python"` is shared by every program that runs under that name, so delete only the files and folders listed above, not the whole folder).
  **This deletes your primer database**: export it first (Primers > Primer Database > Export) if you want to keep it.
- **Only the downloads**: delete the local folder (`$env:LOCALAPPDATA\DNAtelier`). To forget the NCBI key, clear it in the NCBI window.
- **The registry entries**:

  ```powershell
  Remove-Item -Recurse "HKCU:\Software\DNAtelier"
  Remove-Item -Recurse "HKCU:\Software\Classes\DNAtelier.SequenceFile" -ErrorAction SilentlyContinue
  Remove-ItemProperty "HKCU:\Software\RegisteredApplications" -Name DNAtelier -ErrorAction SilentlyContinue
  ```

  The file-association entries also sit under `HKCU:\Software\Classes\Applications\DNAtelier.exe` and, one value each, in `...\Classes\<.gb, .dna, ...>\OpenWithProgids`; the
  complete list is at the top of `app/file_assoc.py`. They are harmless if left (they only name the program in the "Open with" list).
- **Recovery copies**: the `autosave/` folder of the data folder (older versions wrote `*.autosave.gb` next to your files: delete those where they are). `*_run` folders: delete them where they are, next to your files.
- The program itself is a single file with no installer: delete `DNAtelier.exe` (and a leftover `DNAtelier.exe.old` beside it after an update).

## Your files

DNAtelier reads and writes only the files you open, save or export, the autosave copies and the run folders described above. It never modifies a `.dna`
file (edits are saved as GenBank). Keep copies of your originals anyway: this is an early test version.

## Questions

Open an issue on GitHub (https://github.com/OpenDNA-project/DNAtelier/issues/new/choose), or write to `opendnaproject@gmail.com`.
