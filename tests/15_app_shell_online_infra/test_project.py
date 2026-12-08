"""app/project.py (name, version, links) agrees with the build files, and the exe recipe bundles every data file the app reads.

A release bumps the version in three places (project.py, core/Cargo.toml, core/pyproject.toml); the first test fails if one is forgotten.
Also: the data folder of the program's old name is copied over once.
"""

import re
import struct
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]

import project

SPEC = (ROOT / "packaging" / "DNAtelier.spec").read_text(encoding="utf-8")
LABEL_CALLS = {"QPushButton", "addButton", "addAction", "QAction", "addMenu", "setWindowTitle"}   # their first text is a label
TITLED = {"QMessageBox", "QInputDialog", "QFileDialog"}   # QMessageBox.warning(parent, "Title", ...): the second argument


def _labels(source):
    """Every label written in `source`: the text of buttons, menus and window titles, main.py's action(menu, "Label", ...), and the
    title of message and file dialogs; both branches of `a if c else b`. An f-string or a name is not seen."""
    import ast

    def texts(node):
        if isinstance(node, ast.Constant) and isinstance(node.value, str):
            return [node.value]
        if isinstance(node, ast.IfExp):
            return texts(node.body) + texts(node.orelse)
        return []

    found = []
    for call in (n for n in ast.walk(ast.parse(source)) if isinstance(n, ast.Call)):
        f, args = call.func, call.args
        name = f.attr if isinstance(f, ast.Attribute) else f.id if isinstance(f, ast.Name) else ""
        if isinstance(f, ast.Attribute) and isinstance(f.value, ast.Name) and f.value.id in TITLED or name == "action":
            found += texts(args[1]) if len(args) > 1 else []
        elif name in LABEL_CALLS and args:
            found += texts(args[0]) or (texts(args[1]) if len(args) > 1 else [])   # addAction(icon, "Label")
    return found


def test_15_15_release_metadata_and_exe_recipe_are_consistent():
    """project.py agrees with the build files: the version is the same in all three places and is major.minor.patch, the links
    are built from the repository name, the name and author are filled in, the updates switch is a bool, every file type
    extension starts with a dot. The exe recipe bundles every data file the app reads (Path(__file__).with_name("x") only works
    in the frozen exe when the spec ships x next to the modules), the files it names exist, the icon is a multi-size ico, and
    CHANGELOG.md has a section for this version and every released section is well formed."""
    # --- version is the same in all three places ---
    cargo = tomllib.loads((ROOT / "core" / "Cargo.toml").read_text(encoding="utf-8"))["package"]["version"]
    pyproject = tomllib.loads((ROOT / "core" / "pyproject.toml").read_text(encoding="utf-8"))["project"]["version"]
    assert project.VERSION == cargo == pyproject, (project.VERSION, cargo, pyproject)
    # --- version looks like a release number ---
    # The exe's file version (packaging/DNAtelier.spec) and the release tag (v + VERSION) both rely on major.minor.patch.
    assert re.fullmatch(r"\d+\.\d+\.\d+", project.VERSION), project.VERSION
    # --- links are built from the repository name ---
    owner, name = project.REPO.split("/")
    assert owner and name and "/" not in name
    assert project.REPO_URL == f"https://github.com/{project.REPO}"
    assert project.ISSUES_URL == project.REPO_URL + "/issues"
    assert project.RELEASES_URL == project.REPO_URL + "/releases"
    assert project.LATEST_RELEASE_API == f"https://api.github.com/repos/{project.REPO}/releases/latest"
    for url in (project.REPO_URL, project.ISSUES_URL, project.RELEASES_URL, project.LATEST_RELEASE_API):
        assert url.startswith("https://") and " " not in url
    # --- name and author are filled in ---
    assert project.NAME == "DNAtelier"      # the exe, the settings keys and the release asset are all called this
    assert project.AUTHOR.strip()
    # --- updates switch is a bool ---
    assert isinstance(project.UPDATES_ENABLED, bool)
    # --- every file type extension starts with a dot ---
    assert project.FILE_TYPES
    for ext, label in project.FILE_TYPES.items():
        assert ext.startswith(".") and len(ext) > 1 and ext == ext.lower() and " " not in ext, ext
        assert label.strip(), ext

    # --- CHANGELOG.md: a section for this version, every released section well formed ---
    import changelog
    heads = re.findall(r"^## (.+)$", changelog.text(), re.M)
    assert heads[0] == "Unreleased" and changelog.section(project.VERSION)
    for head in heads[1:]:
        assert re.fullmatch(r"\d+\.\d+\.\d+ \(\d{4}-\d\d-\d\d\)", head), head
        body = changelog.section(head.split()[0])
        parts = re.split(r"^\*\*(.+)\*\*$", body, flags=re.M)   # ["", label, lines, label, lines...]
        labels = parts[1::2]
        assert labels and labels == [c for c in changelog.CATEGORIES if c in labels], (head, labels)   # known labels, in order
        for label, lines in zip(labels, parts[2::2]):
            lines = [l for l in lines.splitlines() if l.strip()]
            assert lines and all(l.startswith("- ") for l in lines), (head, label)

    # --- every data file the app reads is bundled ---
    wanted = set()
    for py in (ROOT / "app").glob("*.py"):
        text = py.read_text(encoding="utf-8")
        wanted.update(re.findall(r'Path\(__file__\)\.with_name\("([^"]+)"\)', text))
    assert {"parts", "sponsors.json", "tools.toml", "vendor"} <= wanted, wanted   # the scan itself still finds them
    for name in wanted:
        assert f'"{name}"' in SPEC, f"app reads {name} but packaging/DNAtelier.spec does not bundle it"
    # Run the spec's data section (everything before the version info, which needs PyInstaller) and read its real `datas`:
    # a name only in a comment or an excludes list is no longer enough. Each file the app reads must land beside the modules
    # (its own name, folder ".") or be the folder a list entry is copied into.
    head, marker, _ = SPEC.partition('# Windows "Details"')
    assert marker, "the spec's data section is no longer followed by the version info: update this split"
    ns = {"SPECPATH": str(ROOT / "packaging"), "__name__": "spec_data"}
    exec(compile(head, "DNAtelier.spec", "exec"), ns)
    for name in wanted:
        assert any((Path(src).name == name and dest == ".") or dest == name for src, dest in ns["datas"]), \
            f"app reads {name} but packaging/DNAtelier.spec's datas does not bundle it"
    # The protein viewer's library is reached through the vendor folder.
    assert 'APP / "vendor" / "3Dmol-min.js"' in SPEC and 'APP / "vendor" / "3Dmol.LICENSE"' in SPEC

    # --- files named in the exe recipe exist ---
    for rel in re.findall(r'\(APP / "([^"]+)"', SPEC) + re.findall(r'\(ROOT / "([^"]+)"', SPEC):
        assert (ROOT / "app" / rel).exists() or (ROOT / rel).exists(), rel
    for rel in ("app/parts/ncbi_vectors.tsv", "app/tools.toml", "app/sponsors.json", "app/vendor/3Dmol-min.js", "app/vendor/3Dmol.LICENSE", "LICENSE"):
        assert (ROOT / rel).exists(), rel

    # --- icon is a multi-size ico ---
    data = (ROOT / "packaging" / "DNAtelier.ico").read_bytes()
    reserved, kind, count = struct.unpack_from("<HHH", data)
    assert (reserved, kind) == (0, 1)
    sizes = set()
    for i in range(count):
        w, h, _, _, _, bpp, length, offset = struct.unpack_from("<BBBBHHII", data, 6 + 16 * i)
        sizes.add(w or 256)
        assert w == h and bpp == 32 and offset + length <= len(data)
    assert {16, 32, 48, 256} <= sizes, sizes


def test_15_19_the_function_index_lists_every_function_as_it_stands():
    """docs/FUNCTIONS.md, the page an agent reads before writing a helper, is the code as it is: a function added, renamed or
    removed without rebuilding it makes this fail, so the page can never quietly describe an older program."""
    sys.path.insert(0, str(ROOT / "scripts"))
    import function_index

    assert function_index.main(["--check"]) == 0, "run scripts/function_index.py and commit docs/FUNCTIONS.md"
    page = function_index.PAGE.read_text(encoding="utf-8")
    assert "do not edit" in page, "the page says it is generated"
    for signature, _ in function_index.python_functions()["primer_panel.py"]:
        assert f"`{signature}`" in page
    assert "`score(checks)`" in page and "`intrinsic_checks(sequence, core=None)`" in page, "the one primer ruleset is findable"


def test_15_17_previous_name_data_comes_along_and_the_layout_number_is_stamped(tmp_path, monkeypatch):
    """After a rename (project.PREVIOUS_NAME) the data folder of the previous name comes along once and stays as it was (its downloads
    move instead); the settings file is stamped with the number of its layout, and a number a newer version wrote is never lowered."""
    import storage
    import tool_settings
    old, new = tmp_path / "OldName", tmp_path / "DNAtelier"
    (old / "logs").mkdir(parents=True)
    (old / "primers.tsv").write_text("name\tsequence\n", encoding="utf-8")
    assert storage.copy_previous(new, "OldName") is True
    assert (new / "primers.tsv").read_text(encoding="utf-8") == "name\tsequence\n" and (new / "logs").is_dir()
    assert (old / "primers.tsv").exists(), "the old folder is left as it was"
    (new / "primers.tsv").write_text("changed", encoding="utf-8")
    assert storage.copy_previous(new, "OldName") is False and (new / "primers.tsv").read_text(encoding="utf-8") == "changed", "never copies over the new folder"
    assert storage.copy_previous(tmp_path / "elsewhere" / "DNAtelier", "OldName") is False, "nothing to copy when there is no old folder"
    (tmp_path / "local" / "OldName" / "genomes").mkdir(parents=True)
    assert storage.copy_previous(tmp_path / "local" / "DNAtelier", "OldName", move=True) is True
    assert (tmp_path / "local" / "DNAtelier" / "genomes").is_dir() and not (tmp_path / "local" / "OldName").exists(), "downloads move, no second copy"

    data = tmp_path / "data"
    monkeypatch.setenv("DNATELIER_DATA_DIR", str(data))
    monkeypatch.setattr(tool_settings, "_cache", {})
    tool_settings.stamp_format()
    assert int(storage.settings_store().value(tool_settings.FORMAT_KEY)) == tool_settings.FORMAT
    storage.settings_store().setValue(tool_settings.FORMAT_KEY, tool_settings.FORMAT + 1)
    tool_settings.stamp_format()
    assert int(storage.settings_store().value(tool_settings.FORMAT_KEY)) == tool_settings.FORMAT + 1, "a number a newer version wrote is not lowered"

    # layout 2 -> 3: "Open files in tabs" (on / off) became "Open files" (in tabs / in a side panel / in windows of their own)
    for old, new in (("false", "windows"), ("true", "tabs")):
        s = storage.settings_store()
        s.setValue(tool_settings.FORMAT_KEY, 2)
        s.setValue("View/open_in_tabs", old)
        monkeypatch.setattr(tool_settings, "_cache", {})
        tool_settings.stamp_format()
        assert tool_settings.value(tool_settings.VIEW, "open_files") == new and s.value("View/open_in_tabs") is None, old


def test_15_16_welcome_slots_hold_four_and_expire(tmp_path, monkeypatch):
    """The welcome page's slots show up to four, and a slot with an "until" date is empty after it; the shipped file names only
    pictures that exist; the page opens at the first start of the day, or at every start when the user asks."""
    from datetime import date
    import json
    import sponsors
    for s in sponsors.load(date(2000, 1, 1))[0]:   # the shipped file, read at a date before any slot expires: every slot is checked
        for key in ("image", "image_dark"):
            assert key not in s or (sponsors.FILE.parent / s[key]).is_file(), s[key]
    f = tmp_path / "s.json"
    five = [{"name": n, "until": "2026-12-31"} for n in "ABCDE"]
    f.write_text(json.dumps({"slots": five, "heading": "VOTE"}), encoding="utf-8")
    monkeypatch.setattr(sponsors, "FILE", f)
    assert sponsors.load(date(2026, 12, 31)) == (five[:4], "", "VOTE")   # the last day of "until"; a fifth slot is not shown
    assert sponsors.load(date(2027, 1, 1))[0] == [{}, {}, {}, {}]   # one day after
    f.write_text(json.dumps({"slots": [{"name": "A"}]}), encoding="utf-8")
    assert sponsors.load() == ([{"name": "A"}, {}, {}], "", "SPONSORED")   # no "until": never expires; padded to three, old default
    # It opens by itself once a day by default; ticking "Show at every startup" opens it at each start.
    assert sponsors.due() and not sponsors.every_start()
    sponsors.settings().setValue("sponsors/last_shown", date.today().isoformat())
    assert not sponsors.due()
    import tool_settings
    tool_settings.set_value(tool_settings.START_PAGE, "every_start", True)
    assert sponsors.due()
    tool_settings.set_value(tool_settings.START_PAGE, "every_start", False)


def test_15_18_buttons_have_readable_roles_and_title_case_labels():
    """Every colour role of a button (button_style.py) has its four colours in both themes, its letters at 4.5 to 1 or better on
    each fill; a status line has the one mark and colour of its level; and every label written in app/ (buttons, menus, window
    and message titles) is in Title Case, as button_style.title_case writes it."""
    from PySide6.QtGui import QColor
    import button_style
    import theme
    from editor import contrast
    assert button_style.title_case("save pair to primer database…") == "Save Pair to Primer Database…"
    assert button_style.title_case("use for off-target checks") == "Use for Off-target Checks"
    assert button_style.title_case("Install pLannotate…") == "Install pLannotate…"   # a word with an inner capital is kept
    assert button_style.title_case("+ file") == "+ File" and button_style.title_case("Of the") == "Of the"
    assert button_style.title_case("move up") == "Move Up" and button_style.title_case("save as…") == "Save as…" and button_style.title_case("check with IDT") == "Check with IDT"
    assert button_style.title_case("export as GenBank (.gb)…") == "Export as GenBank (.gb)…"   # an extension is kept
    assert button_style.title_case("update /translation now") == "Update /translation Now"   # so is a qualifier
    assert button_style.title_case("open hub.txt for table2asn") == "Open hub.txt for table2asn"   # and a file or tool name
    assert button_style.status_html("3 < 4") == "3 &lt; 4"   # no level: the text as it is, escaped
    assert button_style.status_html("Every junction fits", "ok") == f"<span style='color:{theme.hex('status_ok')}'>✓ Every junction fits</span>"
    assert button_style.status_html("No product", "bad").startswith(f"<span style='color:{theme.hex('status_bad')}'>✗ ")
    for role in theme.BUTTON_ROLES:
        for dark in (0, 1):
            text = QColor(theme.ROLES[f"{role}_text"][dark])
            for step in ("", "_hover", "_pressed"):
                assert contrast(text, QColor(theme.ROLES[role + step][dark])) >= 4.5, (role + step, dark)
    wrong = [(path.name, text) for path in sorted((ROOT / "app").glob("*.py")) for text in _labels(path.read_text(encoding="utf-8"))
             if text.replace("&", "") != button_style.title_case(text.replace("&", ""))]
    assert not wrong, wrong


def test_15_20_no_code_derives_the_hull_of_a_feature_from_its_spans_outside_units():
    """The core holds a feature across the origin of a circle as ONE range that ends past the length (join(4800..4862,1..20) is
    (4799, 4882)); a position is read modulo the length. So `f.spans` is not a list of places inside the sequence, and the way to
    read what a feature covers is app/units.py: `read_dna` for its bases, `pieces` for ranges cut at the origin (to slice or draw),
    `extent` for the hull. Slicing the sequence or counting positions straight from `.spans` (it silently stops at the end of the
    sequence, which drops the part after the origin) fails here. The primer sites the editor builds are the exception: their spans
    are cut at the origin already (the line says "primer site"), and `mutation.coding_positions` reads its positions modulo the length.
    A hull taken by hand (a min() or max() over the ranges of `.spans`) is the same mistake and fails too: use `units.extent`."""
    reads = re.compile(r"(?:\.sequence\(|\brange\(|\[s:e\]|\[a:b\]).*\.spans\b|\.spans\b.*(?:\.sequence\(|\brange\()")
    found = [f"{path.name}:{n}: {line.strip()}" for path in sorted((ROOT / "app").glob("*.py")) if path.name != "units.py"
             for n, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1)
             if reads.search(line) and not any(ok in line for ok in ("site.spans", "primer site", "% n"))]
    assert not found, "\n".join(found)
    # a hull taken by hand from the ranges is the same mistake from the other side: use units.extent
    hull = re.compile(r"\b(?:min|max)\([^()]*\bfor\b[^()]*\bin [\w.]*\.spans\b")
    found = [f"{path.name}:{n}: {line.strip()}" for path in sorted((ROOT / "app").glob("*.py")) if path.name != "units.py"
             for n, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1) if hull.search(line)]
    assert not found, "\n".join(found)


def test_15_27_every_test_is_numbered_in_its_category_and_described_in_the_report():
    """Each test, Python and Rust, is named test_CC_NN_... (Rust: tCC_NN_...) in the folder of category CC with no number skipped or
    repeated, and tests/report.html describes it and describes no test that is gone: a test added or renamed without its
    entry (python scripts/test_report.py --run) makes this fail."""
    sys.path.insert(0, str(ROOT / "scripts"))
    import test_report

    tests = test_report.python_tests() + test_report.rust_tests()
    assert test_report.check_names(tests) == []
    _, data = test_report.read_report()
    described = {t["id"] for t in data["tests"] if t.get("described")}
    ids = {t["id"] for t in tests}
    assert sorted(ids - described) == [], "tests with no entry in the report"
    assert sorted({t["id"] for t in data["tests"]} - ids) == [], "report entries of tests that no longer exist"



def test_15_33_the_tutorial_files_and_the_guide_are_bundled_and_the_tutorial_anchor_resolves(monkeypatch):
    """Help > Tutorial needs five bundled files (the plasmid it opens, the clone and the reads the chapter uses, and the HTML guide) and a
    guide with a chapter-0 anchor to open at: without them the exe would send a new user to a page that is not there. A build with no local
    guide falls back to the page on GitHub."""
    import tutorial
    for name in ("tutorial_plasmid.gb", "tutorial_clone.gb", "tutorial_reads.bam", "tutorial_reads.bam.bai"):
        assert f'"demo" / "{name}", "demo"' in SPEC, name
        assert (ROOT / "demo" / name).is_file(), name
    assert '"docs" / "guide" / "DNAtelier-guide.html", "guide"' in SPEC
    assert tutorial.plasmid() == ROOT / "demo" / "tutorial_plasmid.gb"
    html = tutorial.guide().read_text(encoding="utf-8")
    assert f'id="{tutorial.ANCHOR}"' in html and "tutorial_reads.bam" in html
    url = tutorial.guide_url()
    assert url.isLocalFile() and url.fragment() == "chapter-0"
    monkeypatch.setattr(tutorial, "guide", lambda: None)
    assert tutorial.guide_url().toString() == tutorial.ONLINE and tutorial.ONLINE.endswith("#chapter-0")


def test_15_34_the_readme_links_and_pictures_resolve_and_it_stays_short():
    """The README is the first page a new user sees: a picture or link that points nowhere, or a page that grew back into a wall of text, defeats
    its purpose. Every relative link and image must be a file of the repository, and a `#chapter-N` anchor must exist in the guide."""
    text = (ROOT / "README.md").read_text(encoding="utf-8")
    assert len(text.splitlines()) <= 120
    guide = (ROOT / "docs" / "guide" / "DNAtelier-guide.md").read_text(encoding="utf-8")
    targets = re.findall(r"\]\(([^)\s]+)\)", text) + re.findall(r'(?:src|srcset)="([^"]+)"', text)
    local = [t for t in targets if not t.startswith(("http", "#"))]
    assert len(local) >= 12
    for target in local:
        path, _, anchor = target.partition("#")
        assert (ROOT / path).is_file(), target
        if path.endswith("DNAtelier-guide.md") and anchor.startswith("chapter-"):
            assert re.search(rf'id="{anchor}"|\(#{anchor}\)|<a name="{anchor}"', guide), target
