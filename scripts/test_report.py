"""Refresh the unit-test report, tests/report.html, in place.

report.html is the one record of what every test does: why it matters, what goes in, what must come out, what the answer is
checked against, how strong the check is, review notes, and the result of the last run. Its page code and the written
descriptions (the JSON block `<script id="data">` at the end) are in that one file. This script keeps the rest of the block
in step with the code: it lists every test it finds (Python `def test_*` in tests/NN_category/, Rust `#[test]` in core/src/),
adds the results of the last run, and reports tests without a description and descriptions whose test no longer exists.

    python scripts/test_report.py --run      # runs pytest and cargo test, then refreshes report.html
    python scripts/test_report.py            # refreshes it without results ("not run")
    python scripts/test_report.py --junit junit.xml --cargo cargo.txt   # from outputs you already have

Tests are numbered: Python `test_CC_NN_what_it_does` in tests/CC_category/, Rust `tCC_NN_what_it_does`, CC the category (CATEGORIES
below), NN counting the tests of that category, Python and Rust together. The script checks that too, and exits 1 on any problem.
"""
import argparse
import ast
import datetime
import json
import os
import re
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REPORT = ROOT / "tests" / "report.html"
DATA = re.compile(r'(<script type="application/json" id="data">)(.*?)(</script>)', re.S)
# folder name of the category in tests/, and its title in the report
CATEGORIES = {
    1: ("file_formats_io", "File formats and I/O"), 2: ("editing_history", "Editing and history"),
    3: ("features_annotation", "Features and annotation"), 4: ("genetic_code_codons", "Genetic code and codons"),
    5: ("proteins", "Proteins"), 6: ("primers", "Primers"), 7: ("search_alignment", "Search and alignment"),
    8: ("restriction_enzymes", "Restriction enzymes"), 9: ("assembly_cloning", "Assembly and cloning"), 10: ("crispr", "CRISPR"),
    11: ("synthesis", "Synthesis"), 12: ("reads_variants", "Reads and variants"), 13: ("plasmid_checkup", "Plasmid checkup"),
    14: ("agent_cli", "Agent command line"), 15: ("app_shell_online_infra", "App shell, online services and release"),
    16: ("windows_widgets", "Windows and widgets (real Qt widgets, offscreen)")}
DESCRIPTION = ["area", "role", "summary", "setup", "purpose", "cases", "oracle", "strength", "issues", "fixed", "verdict", "gaps", "proposal", "evidence"]
NUMBERED = re.compile(r"(?:test_|t)(\d\d)_(\d\d)_")


# ---- the tests in the code ---------------------------------------------------------------------------------------------------
def python_tests():
    out = []
    for path in sorted((ROOT / "tests").rglob("test_*.py")):
        source = path.read_text(encoding="utf-8")
        rel = path.relative_to(ROOT).as_posix()
        for node in ast.parse(source).body:
            if isinstance(node, ast.FunctionDef) and node.name.startswith("test"):
                checks = [ast.unparse(n).split("\n")[0] for n in ast.walk(node) if isinstance(n, ast.Assert)]
                checks += [ast.unparse(n.items[0].context_expr) for n in ast.walk(node)
                           if isinstance(n, ast.With) and "pytest.raises" in ast.unparse(n.items[0].context_expr)]
                out.append({"id": f"{rel}::{node.name}", "file": rel, "name": node.name,
                            "line": node.lineno, "doc": ast.get_docstring(node) or "", "checks": checks})
    return out


def rust_tests():
    out = []
    for path in sorted((ROOT / "core" / "src").glob("*.rs")):
        lines = path.read_text(encoding="utf-8").splitlines()
        for i, line in enumerate(lines):
            if line.strip() != "#[test]":
                continue
            j = i + 1
            while not re.match(r"\s*fn ", lines[j]):
                j += 1
            name = re.match(r"\s*fn (\w+)", lines[j]).group(1)
            doc, k = [], i - 1
            while k >= 0 and lines[k].strip().startswith("///"):
                doc.insert(0, lines[k].strip()[3:].strip())
                k -= 1
            body, depth, m = [], 0, j
            while m < len(lines):
                depth += lines[m].count("{") - lines[m].count("}")
                body.append(lines[m])
                if depth <= 0 and "{" in "".join(body):
                    break
                m += 1
            checks = [b.strip() for b in body if re.search(r"\bassert(_eq|_ne)?!", b)]
            out.append({"id": f"core/src/{path.name}::tests::{name}", "file": f"core/src/{path.name}", "name": name,
                        "line": j + 1, "doc": " ".join(doc), "checks": checks})
    return out


def check_names(tests):
    """Problems with the numbering: a name without CC_NN, a category that does not match the folder, a number used twice or skipped."""
    problems, seen = [], {}
    for t in tests:
        m = NUMBERED.match(t["name"])
        if not m:
            problems.append(f"{t['id']}: the name does not start with test_CC_NN_ (Rust: tCC_NN_)")
            continue
        cat, num = int(m.group(1)), int(m.group(2))
        if cat not in CATEGORIES:
            problems.append(f"{t['id']}: category {cat:02d} does not exist")
            continue
        if t["file"].startswith("tests/") and not t["file"].startswith(f"tests/{cat:02d}_{CATEGORIES[cat][0]}/"):
            problems.append(f"{t['id']}: category {cat:02d} but the file is not in tests/{cat:02d}_{CATEGORIES[cat][0]}/")
        t["category"], t["number"] = cat, num
        seen.setdefault((cat, num), []).append(t["id"])
    for (cat, num), ids in sorted(seen.items()):
        if len(ids) > 1:
            problems.append(f"number {cat:02d}_{num:02d} is used {len(ids)} times: " + ", ".join(ids))
    for cat in sorted({c for c, _ in seen}):
        missing = sorted(set(range(1, max(n for c, n in seen if c == cat) + 1)) - {n for c, n in seen if c == cat})
        if missing:
            problems.append(f"category {cat:02d} skips the numbers {missing}")
    return problems


# ---- results of the last run -------------------------------------------------------------------------------------------------
def junit_results(path):
    results = {}
    for case in ET.parse(path).getroot().iter("testcase"):
        file = case.get("classname", "").replace(".", "/") + ".py"           # tests.01_x.test_y -> tests/01_x/test_y.py
        status, message = "passed", ""
        for child in case:
            if child.tag in ("failure", "error"):
                status, message = "failed", (child.get("message") or "")[:300]
            elif child.tag == "skipped":
                status, message = "skipped", (child.get("message") or "")[:300]
        # A parametrized test is one entry per case ("name[plasmid_gb]"): they are one test here. One failing case fails
        # it; otherwise it ran if any case ran, and only counts as skipped when every case was skipped.
        key = f"{file}::{re.sub(r'\[.*\]$', '', case.get('name', ''))}"
        was, seconds, before = results.get(key, ("skipped", 0.0, ""))
        if was == "failed" or (was == "passed" and status == "skipped"):
            status, message = was, before
        results[key] = (status, seconds + float(case.get("time", 0)), message)
    return results


def cargo_results(path):
    results = {}
    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        m = re.match(r"test (\w+)::tests::(\w+) \.\.\. (ok|FAILED|ignored)", line)
        if m:
            status = {"ok": "passed", "FAILED": "failed", "ignored": "skipped"}[m.group(3)]
            results[f"core/src/{m.group(1)}.rs::tests::{m.group(2)}"] = (status, None, "")
    return results


def run_suites(folder):
    """pytest and cargo test, one after the other; returns the paths of the two outputs."""
    junit, cargo = Path(folder) / "junit.xml", Path(folder) / "cargo.txt"
    env = {**os.environ, "QT_QPA_PLATFORM": os.environ.get("QT_QPA_PLATFORM", "offscreen"), "PYO3_PYTHON": sys.executable}
    subprocess.run([sys.executable, "-m", "pytest", "-q", "tests", f"--junitxml={junit}"], cwd=ROOT, env=env)
    with open(cargo, "w", encoding="utf-8") as out:
        subprocess.run(["cargo", "test"], cwd=ROOT / "core", env=env, stdout=out, stderr=subprocess.STDOUT)
    return junit, cargo


# ---- the report --------------------------------------------------------------------------------------------------------------
def read_report():
    page = REPORT.read_text(encoding="utf-8")
    return page, json.loads(DATA.search(page).group(2).replace("<\\/", "</"))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--run", action="store_true", help="run pytest and cargo test first")
    ap.add_argument("--junit", help="junit.xml of a pytest run")
    ap.add_argument("--cargo", help="output of cargo test")
    ap.add_argument("--repo", help="GitHub URL of the repository (source links in the page)")
    args = ap.parse_args()
    page, data = read_report()
    described = {t["id"]: t for t in data["tests"]}
    tests = python_tests() + rust_tests()
    problems = check_names(tests)
    results = {}
    with tempfile.TemporaryDirectory() as tmp:
        if args.run:
            args.junit, args.cargo = run_suites(tmp)
        if args.junit:
            results.update(junit_results(args.junit))
        if args.cargo:
            results.update(cargo_results(args.cargo))
        rows = []
        for t in tests:
            d = described.get(t["id"]) or {}
            status, seconds, message = results.get(t["id"], ("not run", None, ""))
            row = {"id": t["id"], "file": t["file"], "name": t["name"], "line": t["line"],
                   "suite": "py" if t["file"].endswith(".py") else "rs", "category": t.get("category", 0), "number": t.get("number", 0),
                   "result": status, "seconds": seconds, "message": message, "described": bool(d), "doc": t["doc"], "checks": t["checks"]}
            row.update({k: d[k] for k in DESCRIPTION if k in d})
            for k in ("issues", "fixed", "gaps"):   # the page reads these as lists
                if isinstance(row.get(k), str):
                    row[k] = [row[k]]
            rows.append(row)
    rows.sort(key=lambda r: (r["category"], r.get("number", 0)))
    stale = sorted(set(described) - {t["id"] for t in tests})
    undescribed = [r["id"] for r in rows if not r["described"]]
    if args.repo:
        data["repo"] = args.repo.rstrip("/")
    data.update({"generated": datetime.date.today().isoformat(), "tests": rows,
                 "categories": {str(k): v[1] for k, v in CATEGORIES.items()}})
    block = json.dumps(data, ensure_ascii=False, indent=1).replace("</", "<\\/")
    REPORT.write_text(DATA.sub(lambda m: m.group(1) + block + m.group(3), page, count=1), encoding="utf-8")
    count = {k: sum(r["result"] == k for r in rows) for k in ("passed", "failed", "skipped", "not run")}
    print(f"{len(rows)} tests ({sum(r['suite'] == 'py' for r in rows)} Python, {sum(r['suite'] == 'rs' for r in rows)} Rust): "
          + ", ".join(f"{v} {k}" for k, v in count.items() if v) + f" -> {REPORT.relative_to(ROOT)}")
    for title, items in (("Tests without a description", undescribed), ("Descriptions whose test no longer exists", stale), ("Numbering", problems)):
        if items:
            print(f"\n{title} ({len(items)}):\n  " + "\n  ".join(items))
    return 1 if (undescribed or stale or problems or count["failed"]) else 0


if __name__ == "__main__":
    sys.exit(main())
