"""WSL, the Linux inside Windows where the Optional tools run (pLannotate and the Terminal's tools, see runner.py): why it cannot
run them on this computer (problem, with its fix in PROBLEMS) and starting its install (install). The window asks it from the
Terminal's banner and Run Setup Again; the command line from `wsltools`. Elsewhere than on Windows the tools run in bash and there is
nothing to check."""
import os
import shutil
import subprocess

import runner

HELP = ("WSL is not set up on this computer. Install it from the Terminal's banner (Install WSL…: one administrator prompt, then "
        "restart Windows), or in an administrator terminal: wsl --install. See the guide, Setting up the Optional tools.")
GUIDE_ANCHOR = "optional-tools"   # the guide's section on setting up WSL and the Optional tools
# What problem() finds when WSL cannot run the tools, each with what the user does about it.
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
AFTER_INSTALL = ("When the window says it is done, restart Windows. Ubuntu then opens by itself and asks for a Linux username and "
                 "password (any you will remember). After that, come back and press Install.")
NO_WINDOW = getattr(subprocess, "CREATE_NO_WINDOW", 0) if os.name == "nt" else 0   # no console window flashes up behind the application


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


def _text(argv, timeout):
    """(text, exit status) of a wsl.exe command; wsl.exe's own messages are UTF-16, those of Linux programs UTF-8."""
    done = subprocess.run(argv, capture_output=True, timeout=timeout, creationflags=NO_WINDOW)
    raw = done.stdout + done.stderr
    return raw.decode("utf-16-le" if b"\x00" in raw else "utf-8", "replace").replace("\x00", ""), done.returncode


def problem():
    """Why WSL cannot run the tools on this computer: a key of PROBLEMS, or "" when it cannot be named (or not on Windows). Starts
    WSL twice, up to a minute when the distribution hangs."""
    if not runner.use_wsl():
        return ""
    if shutil.which("wsl") is None:
        return "no_wsl"
    try:
        listing = _text(["wsl", "-l", "-v"], 30)
    except (OSError, subprocess.TimeoutExpired):
        return "no_wsl"
    if problem_from(listing, "ok"):   # the listing alone says it: WSL is not started a second time
        return problem_from(listing, "ok")
    try:
        text, code = _text(["wsl", "-e", "sh", "-c", "command -v bash && command -v curl"], 30)
        probe = "ok" if code == 0 else text or f"exit code {code}"
    except subprocess.TimeoutExpired:
        probe = "timeout"
    except OSError as e:
        probe = str(e)
    return problem_from(listing, probe)


def install():
    """Start the install of WSL with Ubuntu in a console window, as administrator (Windows asks first). False when it did not start
    (the user said no to the administrator prompt)."""
    import ctypes
    # /k: the window stays open, so its last lines can be read
    return ctypes.windll.shell32.ShellExecuteW(None, "runas", "cmd.exe", "/k wsl --install -d Ubuntu", None, 1) > 32
