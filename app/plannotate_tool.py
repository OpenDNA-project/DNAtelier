"""pLannotate, the plasmid annotator of the Barrick lab, used beside DNAtelier's own Features Database. It is a separate tool, not
part of DNAtelier: it is installed by itself (conda, from bioconda, with its own databases) in its own environment, and DNAtelier calls
pLannotate's own function in it (plannotate_run.py), so what comes back is exactly what pLannotate finds.

    McGuffie MJ, Barrick JE. pLannotate: engineered plasmid annotation. Nucleic Acids Res 49(W1), W516-W522 (2021).
    doi:10.1093/nar/gkab374, https://github.com/barricklab/pLannotate (GPL-3.0)

Where it runs is the same as the Terminal's tools (runner.py): inside WSL on Windows, bash elsewhere, in the conda environment
`dnatelier-plannotate`. Installing WSL itself is left to the user (it needs an administrator and a restart).
"""
import hashlib
import json
import os
import shlex
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace

import runner

ENV = "dnatelier-plannotate"
NAME = "pLannotate"
CITATION = "McGuffie MJ, Barrick JE. pLannotate: engineered plasmid annotation. Nucleic Acids Res 49(W1), W516-W522 (2021)."
DOI = "10.1093/nar/gkab374"
MAX_LENGTH = 50_000    # pLannotate's own limit ("are you sure this is an engineered plasmid?"); a longer sequence is not sent
WSL_HELP = ("WSL is not set up on this computer. Install it from the Terminal's banner (Install WSL…: one administrator prompt, then restart Windows), or in an administrator terminal: wsl --install. See the guide, Setting up the Optional tools.")
GUIDE_ANCHOR = "optional-tools"   # the guide's section on setting up WSL and the Optional tools
# What wsl_problem finds when WSL cannot run the tools, each with what the user does about it.
PROBLEMS = {
    "no_wsl": "WSL is not installed. Press Install WSL… (one administrator prompt), then restart Windows.",
    "wsl_off": "WSL is installed but turned off. Press Install WSL… (it turns it on), then restart Windows.",
    "virtualization": ("WSL cannot start: virtualization is turned off in this computer's BIOS/UEFI settings (error 0x80370102). "
                       "Turn on Intel VT-x or AMD-V (SVM) there, then try again."),
    "no_distribution": "WSL has no Linux distribution yet. Press Install WSL… to add Ubuntu, then restart Windows.",
    "not_set_up": ("Ubuntu has not finished its first start. Open Ubuntu from the Start menu, choose a Linux username and password "
                   "(any you will remember: they are only for Linux), then try again."),
    "docker_default": ("The default WSL distribution is Docker's, which cannot run the tools. Make Ubuntu the default, in a terminal: "
                       "wsl --set-default Ubuntu (add Ubuntu first if it is missing: wsl --install -d Ubuntu)."),
    "no_bash": "The default WSL distribution has no bash or curl. Make Ubuntu the default, in a terminal: wsl --set-default Ubuntu.",
}
FIXED_BY_INSTALL = ("no_wsl", "wsl_off", "no_distribution")   # the problems the Install WSL… button fixes
AFTER_INSTALL_WSL = ("When the window says it is done, restart Windows. Ubuntu then opens by itself and asks for a Linux username and "
                     "password (any you will remember). After that, come back and press Install.")
HELPER = Path(__file__).with_name("plannotate_run.py")
_cache = {}    # (sequence hash, circular) -> rows: the window asks again at every change of its settings
_missing = []  # [True] once the search found pLannotate not installed


NO_WINDOW = getattr(subprocess, "CREATE_NO_WINDOW", 0) if os.name == "nt" else 0   # no console window flashes up behind the application


class PlannotateError(Exception):
    pass


class NotInstalled(PlannotateError):
    pass


def _run(script, timeout=None, **kwargs):
    """Run bash text (in WSL on Windows). Returns the CompletedProcess; no console window flashes up behind the application."""
    try:
        return subprocess.run(runner.command_line(["-lc", script]), capture_output=True, text=True, encoding="utf-8", errors="replace",
                              timeout=timeout, creationflags=NO_WINDOW, **kwargs)
    except OSError as e:   # no wsl.exe
        raise PlannotateError(f"{WSL_HELP} ({e})") from None
    except subprocess.TimeoutExpired as e:   # it hangs
        raise PlannotateError(f"Timed out: {e}") from None


def env_lookup():
    """bash that sets E to the folder of the pLannotate environment and puts its programs first on PATH (blastn, diamond and
    cmscan are found by name); E stays empty when there is none."""
    bases = " ".join(runner.CONDA_BASES)
    return (f'E=; for b in {bases}; do [ -x "$HOME/$b/envs/{ENV}/bin/python" ] && E="$HOME/$b/envs/{ENV}" && break; done; '
            '[ -n "$E" ] && export PATH="$E/bin:$PATH"; ')


def _status_script():
    return env_lookup() + f'[ -n "$E" ] && python {shlex.quote(runner.shell_path(HELPER))} --status || echo missing'


def status():
    """SimpleNamespace(state, version, text, problem). state: "ready"; "no_database" (installed, `plannotate setupdb` not run);
    "missing" (WSL works, pLannotate is not installed); "no_wsl" (then `problem` says why: see wsl_problem). Takes a second or two
    (it starts WSL)."""
    out = ""
    try:
        done = _run(_status_script(), timeout=120)
        out = done.stdout if done.returncode == 0 else ""
    except PlannotateError:
        pass
    return _explained(_state_from(out))


def _explained(state):
    """A no_wsl state with the problem wsl_problem finds and its fix as the text; any other state as it is."""
    if state.state == "no_wsl":
        state.problem = wsl_problem()
        state.text = PROBLEMS.get(state.problem, WSL_HELP)
    return state


def problem_from(listing, probe):
    """The key of PROBLEMS (or "" when nothing is wrong that can be named) from what WSL answered. `listing`: the text of
    `wsl -l -v` with its exit status, (text, code), or None when there is no wsl.exe; `probe`: "ok", "timeout" (the default distribution
    started nothing: its first-start setup waits for a username), or the text of a failed `wsl -e sh` that looks for bash and curl."""
    if listing is None:
        return "no_wsl"
    text, code = listing[0].lower(), listing[1]
    said = text + " " + (probe if probe not in ("ok", "timeout") else "").lower()
    if "0x80370102" in said or "virtualization" in said or "virtual machine platform" in said:
        return "virtualization"
    if "no installed distributions" in text or "0x8004032d" in text:
        return "no_distribution"
    if code != 0:   # the stub wsl.exe of a Windows without the feature: its help text, "is not installed", 0x8007019e
        return "wsl_off"
    default = next((line.lstrip("* ").split()[0] for line in text.splitlines() if line.lstrip().startswith("*")), "")
    if default.startswith("docker-desktop"):
        return "docker_default"
    return "" if probe == "ok" else "not_set_up" if probe == "timeout" else "no_bash"


def _wsl_text(argv, timeout):
    """(text, exit status) of a wsl.exe command; wsl.exe's own messages are UTF-16, those of Linux programs UTF-8."""
    done = subprocess.run(argv, capture_output=True, timeout=timeout, creationflags=NO_WINDOW)
    raw = done.stdout + done.stderr
    return raw.decode("utf-16-le" if b"\x00" in raw else "utf-8", "replace").replace("\x00", ""), done.returncode


def wsl_problem():
    """Why WSL cannot run the tools on this computer: a key of PROBLEMS, or "" when it cannot be named (or not on Windows). Starts
    WSL twice, up to a minute when the distribution hangs."""
    if not runner.use_wsl():
        return ""
    if shutil.which("wsl") is None:
        return "no_wsl"
    try:
        listing = _wsl_text(["wsl", "-l", "-v"], 30)
    except (OSError, subprocess.TimeoutExpired):
        return "no_wsl"
    if problem_from(listing, "ok"):   # the listing alone says it: WSL is not started a second time
        return problem_from(listing, "ok")
    try:
        text, code = _wsl_text(["wsl", "-e", "sh", "-c", "command -v bash && command -v curl"], 30)
        probe = "ok" if code == 0 else text or f"exit code {code}"
    except subprocess.TimeoutExpired:
        probe = "timeout"
    except OSError as e:
        probe = str(e)
    return problem_from(listing, probe)


def install_wsl():
    """Start the install of WSL with Ubuntu in a console window, as administrator (Windows asks first). False when it did not start
    (the user said no to the administrator prompt)."""
    import ctypes
    # /k: the window stays open, so its last lines can be read
    return ctypes.windll.shell32.ShellExecuteW(None, "runas", "cmd.exe", "/k wsl --install -d Ubuntu", None, 1) > 32


def _state_from(out):
    """status() from the text the status script printed (its last line); "" (nothing ran) is no_wsl."""
    word, _, version = (out.strip().splitlines() or [""])[-1].partition(" ")
    if word == "ready":
        return SimpleNamespace(state="ready", version=version, text=f"{NAME} {version}")
    if word == "nodb":
        return SimpleNamespace(state="no_database", version=version, text=f"{NAME} {version} is installed but its databases are not: run the install again.")
    if word == "missing":
        return SimpleNamespace(state="missing", version="", text=f"{NAME} is not installed.")
    return SimpleNamespace(state="no_wsl", version="", text=WSL_HELP, problem="")


TOOLS_MARK = "__dnatelier_tools__"   # between the status line and the list of installed tools in tools_state's output


def tools_state():
    """(status(), {tool: installed}) of pLannotate and the Terminal's tools (DNAtelier-cli wsltools, Help > Run Setup Again), asked in one
    WSL start. Without WSL every tool is False."""
    tools = runner.terminal_tools()
    try:
        out = _run(f"({_status_script()}); echo {TOOLS_MARK}; {runner.installed_tools_script(tools)}", timeout=120).stdout
    except PlannotateError:
        out = ""
    before, mark, after = out.partition(TOOLS_MARK)
    have = set(after.split())
    return _explained(_state_from(before if mark else "")), {t: t in have for t in tools}


def install_script(plannotate=True, terminal=True):
    """bash that installs pLannotate (conda package, then its databases with `plannotate setupdb`) and/or the Terminal's tools.
    Each part is tried even when the other failed; the exit status is that of the worst."""
    parts = []
    if plannotate:
        parts.append(runner.install(["plannotate"], env=ENV, after='echo "== Downloading the pLannotate databases (about 250 MB)" && "$E/bin/plannotate" setupdb'))
    if terminal:
        parts.append(runner.install(runner.terminal_tools()))
    return "r=0; " + "".join(f"{p}; r=$((r|$?)); " for p in parts) + "exit $r"


def install(plannotate=True, terminal=True, out=None):
    """Run the install in the foreground, its text going to the file `out` (default: standard error). Returns the exit code."""
    return subprocess.run(runner.command_line(["-lc", install_script(plannotate, terminal)]), stdout=out or sys.stderr).returncode


def annotate(sequence, circular, run=None):
    """pLannotate's annotations of `sequence`: [{name, kind, start, end, strand, identity, match, database, fragment, note}] (see
    plannotate_run.rows_from), the same call returning the same rows from a cache. `run(work)`: how the search is run (in a thread
    behind a busy dialog); by default, here. Raises PlannotateError (a message for the user)."""
    if len(sequence) > MAX_LENGTH:
        raise PlannotateError(f"{NAME} annotates engineered plasmids of up to {MAX_LENGTH:,} bp; this sequence has {len(sequence):,}.")
    if _missing:    # asked once, and not again until `forget`: every change of a setting would start WSL for nothing
        raise NotInstalled(f"{NAME} is not installed.")
    key = (hashlib.sha1(sequence.encode()).hexdigest(), bool(circular))
    if key not in _cache:
        try:
            _cache[key] = (run or (lambda work: work()))(lambda: _search(sequence, circular))
        except NotInstalled:
            _missing.append(True)
            raise
    return _cache[key]


def _search(sequence, circular):
    with tempfile.TemporaryDirectory(prefix="dnatelier_plannotate_") as folder:
        job, result = Path(folder) / "job.json", Path(folder) / "result.json"
        job.write_text(json.dumps({"sequence": sequence, "circular": bool(circular)}), encoding="utf-8")
        script = env_lookup() + (f'[ -n "$E" ] || {{ echo "{NAME} is not installed" >&2; exit 3; }}; python {shlex.quote(runner.shell_path(HELPER))} '
                                 f'{shlex.quote(runner.shell_path(job))} {shlex.quote(runner.shell_path(result))}')
        done = _run(script, timeout=1800)
        if done.returncode == 3:
            raise NotInstalled(f"{NAME} is not installed.")
        if not result.exists():
            raise PlannotateError((done.stderr or done.stdout or f"exit code {done.returncode}").strip()[-400:])
        answer = json.loads(result.read_text(encoding="utf-8"))
    if "error" in answer:
        raise PlannotateError(answer["error"])
    return answer["rows"]


def forget():
    """After an install: ask again, and search again."""
    _cache.clear()
    _missing.clear()
