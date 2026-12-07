"""Self-update (app/updater.py): which releases are offered, where they may come from, the checksum, install and rollback on fake
files, and the once-a-day throttle. The network and the relaunch are replaced by fakes: nothing is downloaded or started."""

import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import threading
from pathlib import Path
from types import SimpleNamespace

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
ROOT = Path(__file__).resolve().parents[2]

import pytest
import project
import tool_settings
import updater
from storage import local_dir
from updater import Update, UpdateError

EXE_BYTES = b"MZ" + b"fake exe " * 1000
DIGEST = hashlib.sha256(EXE_BYTES).hexdigest()
BASE = f"https://github.com/{project.REPO}/releases/download/v0.2.0"


def release(tag="v0.2.0", assets=True, **extra):
    """The JSON GitHub gives for releases/latest."""
    data = {"tag_name": tag, "html_url": f"{project.REPO_URL}/releases/tag/{tag}", "body": "Fixes things.\n\n**Downloads.** a table of files, and a warning about signing.", "draft": False, "prerelease": False,
            "assets": [{"name": updater.release_asset(tag), "browser_download_url": f"{BASE}/DNAtelier.exe"},
                       {"name": updater.CHECKSUMS, "browser_download_url": f"{BASE}/DNAtelier.exe.sha256"},
                       {"name": "other.zip", "browser_download_url": f"{BASE}/other.zip"}] if assets else []}
    data.update(extra)
    return json.dumps(data)


class Fake:
    """A fake of updater.fetch: the release JSON, the checksum and the exe by URL; remembers the requests."""

    def __init__(self, latest=None, checksum=None, exe=EXE_BYTES, error=None):
        self.latest = release() if latest is None else latest
        self.checksum = f"{DIGEST}  DNAtelier.exe\n" if checksum is None else checksum
        self.exe, self.error, self.requests = exe, error, []

    def __call__(self, url, timeout=30, sink=None, progress=None, cancel=None):
        self.requests.append(url)
        if self.error:
            raise self.error
        if url == project.LATEST_RELEASE_API:
            return self.latest
        if url.endswith(".sha256"):
            return self.checksum
        if sink is None:
            raise AssertionError("the exe must be streamed to a file")
        half = len(self.exe) // 2
        sink.write(self.exe[:half])
        if progress:
            progress(half, len(self.exe))
        if cancel is not None and cancel.is_set():
            raise UpdateError("Download cancelled.")
        sink.write(self.exe[half:])
        if progress:
            progress(len(self.exe), len(self.exe))


def forget_state():
    """The remembered update state and the setting emptied."""
    updater.window_state().remove("updates")
    store = tool_settings.store()
    store.remove("Updates/check")
    store.sync()
    tool_settings._cache.clear()


@pytest.fixture(autouse=True)
def sandbox(monkeypatch):
    """No waiting between retries; the remembered state and the setting empty before and after; updates switched on."""
    monkeypatch.setattr(updater, "RETRY_DELAY", 0)
    monkeypatch.setattr(project, "UPDATES_ENABLED", True)
    monkeypatch.setattr(project, "PING_URL", "")   # never the real counter: a test that pings sets a fake address and a fake sender
    forget_state()
    yield
    forget_state()


def update(**kw):
    values = dict(version="0.2.0", tag="v0.2.0", asset_url=f"{BASE}/DNAtelier.exe", sha256_url=f"{BASE}/DNAtelier.exe.sha256",
                  notes="Notes", page_url=f"{project.REPO_URL}/releases/tag/v0.2.0")
    values.update(kw)
    return Update(**values)


def fresh_dir(parent, name):
    folder = parent / name
    folder.mkdir()
    return folder


def installed_in(folder):
    """A 'running exe' and a downloaded new one in a new folder."""
    folder.mkdir()
    current, new = folder / "DNAtelier.exe", folder / "DNAtelier.exe.new"
    current.write_bytes(b"OLD")
    new.write_bytes(b"NEW")
    return current, new


def fail_replace(monkeypatch, when):
    """os.replace in updater failing with PermissionError for the calls `when(src, dst)` says."""
    real, calls = os.replace, []

    def replace(src, dst):
        calls.append((Path(src).name, Path(dst).name))
        if when(Path(src), Path(dst)):
            raise PermissionError(13, "Access is denied")
        return real(src, dst)
    monkeypatch.setattr(updater.os, "replace", replace)
    return calls


def test_15_22_release_check_offers_only_a_newer_complete_release(monkeypatch):
    """Only a newer, final release with both its exe and checksum on our GitHub repository is offered; versions compare
    numerically; anything else (older, draft, prerelease, missing asset, asset elsewhere, garbage, network error) offers nothing
    and never raises."""
    # --- version comparison and parsing
    for candidate, current, newer in [
        ("v0.10.0", "0.9.0", True), ("0.2.0", "0.1.0", True), ("v1.0.0", "0.99.99", True), ("0.1.1", "0.1.0", True),
        ("1.0", "1.0.0", False), ("1.0.0.1", "1.0", True), ("0.1.0", "0.1.0", False), ("v0.1.0", "0.1.0", False),
        ("0.9.0", "0.10.0", False), ("0.0.9", "0.1.0", False),
        ("0.2.0-beta1", "0.1.0", False), ("latest", "0.1.0", False), ("", "0.1.0", False), (None, "0.1.0", False), ("0.2.0", "dev", False),
    ]:
        assert updater.is_newer(candidate, current) is newer, f"{candidate!r} vs {current!r}"
    assert updater.parse_version("v0.10.0") == (0, 10, 0) and updater.parse_version(" V2.1 ") == (2, 1)
    assert updater.parse_version("1.2.3-rc1") is None and updater.parse_version("1.2.3+build") is None

    # --- each system installs its own file of the release (macOS by processor); the checksum adds .sha256
    base = f"{project.EXE_NAME}_0_7_0"
    assert updater.release_asset("v0.7.0", "win32") == f"{base}-setup.exe"
    assert updater.release_asset("0.7.0", "linux") == f"{base}-linux-x86_64.AppImage"
    with monkeypatch.context() as mac:
        for machine, arch in (("arm64", "arm64"), ("x86_64", "x86_64")):
            mac.setattr(platform, "machine", lambda m=machine: m)
            assert updater.release_asset("v0.7.0", "darwin") == f"{base}-macos-{arch}.zip"
    with monkeypatch.context() as linux:    # a release made for the Windows installer only is no update for a Linux copy
        linux.setattr(sys, "platform", "linux")
        windows_only = json.loads(release())
        windows_only["assets"][0]["name"] = updater.release_asset("v0.2.0", "win32")
        assert updater.release_asset("v0.2.0") not in [a["name"] for a in windows_only["assets"]]
        assert updater.check("0.1.0", Fake(json.dumps(windows_only))).update is None

    # --- release.yml names its files the way the updater looks for them (a drift would leave every copy "without an update")
    workflow = (ROOT / ".github" / "workflows" / "release.yml").read_text(encoding="utf-8")
    with monkeypatch.context() as mac:
        mac.setattr(platform, "machine", lambda: "arm64")
        for system, suffix in (("win32", "-setup.exe"), ("darwin", "-macos-${{ matrix.arch }}.zip"), ("linux", "-linux-x86_64.AppImage")):
            name = updater.release_asset("v0.7.0", system).replace(f"{project.EXE_NAME}_0_7_0", "")
            stem, extension = suffix.rsplit(".", 1)
            assert name == suffix.replace("${{ matrix.arch }}", "arm64"), system
            assert stem in workflow and extension in workflow, (system, suffix)

    # --- a newer release gives the update
    result = updater.check("0.1.0", Fake())
    u = result.update
    assert result.error is None and u.version == "0.2.0" and u.tag == "v0.2.0" and u.notes == "Fixes things."
    assert u.asset_url == f"{BASE}/DNAtelier.exe" and u.sha256_url == f"{BASE}/DNAtelier.exe.sha256"
    assert u.page_url == f"{project.REPO_URL}/releases/tag/v0.2.0"

    # --- the releases API is asked with the project version by default; the module-level fetch is used when none is given
    fake = Fake(release(tag=f"v{project.VERSION}"))
    assert updater.check(fetch=fake).update is None and fake.requests == [project.LATEST_RELEASE_API]
    monkeypatch.setattr(updater, "fetch", Fake())
    assert updater.check("0.1.0").update.version == "0.2.0"

    # --- up to date, older, draft and prerelease offer nothing; a tag that is not a version is reported
    for tag, extra in (("v0.1.0", {}), ("v0.0.9", {}), ("v0.3.0", {"draft": True}), ("v0.3.0", {"prerelease": True}),
                       ("v0.3.0-beta1", {})):
        result = updater.check("0.1.0", Fake(release(tag, **extra)))
        assert result.update is None, tag
        assert (result.error is not None and "not understood" in result.error) == (tag == "v0.3.0-beta1"), (tag, result.error)
    result = updater.check("0.1.0", Fake(release("nightly")))
    assert result.update is None and "nightly" in result.error

    # --- without the exe or its checksum it cannot be installed
    only_exe = json.loads(release())
    only_exe["assets"] = only_exe["assets"][:1]
    only_sum = json.loads(release())
    only_sum["assets"] = only_sum["assets"][1:2]
    for data, missing in ((json.loads(release(assets=False)), updater.release_asset("v0.2.0")),
                          (only_exe, updater.CHECKSUMS), (only_sum, updater.release_asset("v0.2.0"))):
        result = updater.check("0.1.0", Fake(json.dumps(data)))
        assert result.update is None and missing in result.error and result.page_url, missing

    # --- assets on other hosts or other repositories are refused; a page link off GitHub falls back to the releases page
    for url in ("https://evil.example.com/DNAtelier.exe", "http://github.com/x/DNAtelier.exe",
                "https://github.com/someone/else/releases/download/v9/DNAtelier.exe"):
        data = json.loads(release())
        data["assets"][0]["browser_download_url"] = url
        result = updater.check("0.1.0", Fake(json.dumps(data)))
        assert result.update is None and "Refused" in result.error, url
    # the checksum file is held to the same rule: a checksum from elsewhere could vouch for a tampered exe
    for url in ("https://evil.example.com/x.sha256", "http://github.com/x.sha256",
                "https://github.com/someone/else/releases/download/v9/x.sha256"):
        data = json.loads(release())
        data["assets"][1]["browser_download_url"] = url
        result = updater.check("0.1.0", Fake(json.dumps(data)))
        assert result.update is None and "Refused" in result.error, url
    assert updater.check("0.1.0", Fake(release(html_url="https://evil.example.com/x"))).update.page_url == project.RELEASES_URL

    # --- network errors and garbage never raise
    assert updater.check("0.1.0", Fake(error=UpdateError("Could not reach api.github.com: offline"))).error.endswith("offline")
    assert "failed" in updater.check("0.1.0", Fake(error=RuntimeError("boom"))).error
    for junk in ("not json", "[1, 2]", "", b"\xff\xfe\x00"):
        result = updater.check("0.1.0", Fake(junk))
        assert result.update is None and "understood" in result.error


def test_15_23_download_comes_only_from_github_and_is_kept_only_when_it_matches_its_checksum(tmp_path, monkeypatch):
    """The host allow-list (https GitHub hosts only: no look-alikes, credentials, ports or other schemes), enforced by the real
    fetch before any network and on redirects; checksum file forms read or refused; the download verifies and returns the new
    exe, refuses a mismatch, a missing or unreadable checksum and addresses off GitHub; a failed or cancelled download leaves no
    partial file."""
    # --- the host allow-list
    for url, ok in [
        ("https://api.github.com/repos/a/b/releases/latest", True), ("https://github.com/a/b/releases/download/v1/x.exe", True),
        ("https://objects.githubusercontent.com/github-production-release-asset/1", True), ("https://GitHub.com/a", True),
        ("https://release-assets.githubusercontent.com/x", True),
        ("http://github.com/a", False), ("ftp://github.com/a", False), ("https://evil.example.com/github.com", False),
        ("https://github.com.evil.example.com/a", False), ("https://evilgithub.com/a", False), ("https://user:pw@github.com/a", False),
        ("https://github.com@evil.example.com/a", False), ("https://github.com:8443/a", False), ("https://gist.github.com/a", False),
        ("", False), (None, False), ("file:///C:/x.exe", False),
    ]:
        if ok:
            assert updater.check_url(url) == url, f"{url!r}"
        else:
            with pytest.raises(UpdateError):
                updater.check_url(url)

    # --- the real fetch refuses a bad address before any network
    def no_network(*a, **k):
        raise AssertionError("must not connect")
    monkeypatch.setattr(updater.urllib.request, "build_opener", no_network)
    with pytest.raises(UpdateError):
        updater.fetch("http://github.com/a/b")
    with pytest.raises(UpdateError):
        updater.fetch("https://evil.example.com/a")

    # --- a redirect to another host is refused
    handler = updater._SafeRedirects()
    request = updater.urllib.request.Request("https://github.com/a/b/releases/download/v1/DNAtelier.exe")
    with pytest.raises(UpdateError):
        handler.redirect_request(request, None, 302, "Found", {}, "https://evil.example.com/DNAtelier.exe")
    assert handler.redirect_request(request, None, 302, "Found", {}, "https://objects.githubusercontent.com/x") is not None
    # ... and fetch() really uses that guard: the opener it builds carries _SafeRedirects (no network: the opener is recorded, then stopped)
    seen = []

    def recorder(*handlers):
        seen.extend(handlers)
        raise updater.urllib.error.URLError("stopped by the test")
    with monkeypatch.context() as patch:
        patch.setattr(updater.urllib.request, "build_opener", recorder)
        with pytest.raises(UpdateError):
            updater.fetch("https://github.com/a/b/releases/download/v1/DNAtelier.exe")
    assert any(h is updater._SafeRedirects or isinstance(h, updater._SafeRedirects) for h in seen), seen

    # --- a disk that fills up while the download is written is said as that, not as GitHub being out of reach
    class Reply:
        headers = {"Content-Length": "4"}
        read = lambda self, size, chunks=[b"data", b""]: chunks.pop(0)
        __enter__ = lambda self: self
        __exit__ = lambda self, *a: False

    class Full:
        def write(self, chunk):
            raise OSError(28, "No space left on device")
    with monkeypatch.context() as patch:
        patch.setattr(updater.urllib.request, "build_opener", lambda *handlers: SimpleNamespace(open=lambda request, timeout: Reply()))
        with pytest.raises(UpdateError, match="could not be written.*No space left"):
            updater.fetch("https://github.com/a/b/releases/download/v1/DNAtelier.exe", sink=Full())

    # --- checksum file forms
    NAME = "DNAtelier_0_2_0-setup.exe"
    assert updater.parse_checksum(f"{DIGEST}  {NAME}\n", NAME) == DIGEST
    assert updater.parse_checksum(f"{DIGEST} *{NAME}", NAME) == DIGEST
    assert updater.parse_checksum(DIGEST + "\n", NAME) == DIGEST
    assert updater.parse_checksum(f"{DIGEST.upper()}  {NAME}", NAME) == DIGEST
    assert updater.parse_checksum(f"{'a' * 64}  other.zip\n{DIGEST}  {NAME}\n", NAME) == DIGEST
    assert updater.parse_checksum((DIGEST + "\r\n").encode("utf-16"), NAME) == DIGEST          # PowerShell's > writes UTF-16 with a BOM
    assert updater.parse_checksum(b"\xef\xbb\xbf" + DIGEST.encode(), NAME) == DIGEST
    for bad in ("", "hello", "abc  DNAtelier.exe", f"{DIGEST}  other.zip", DIGEST[:-1], DIGEST + "0"):
        assert updater.parse_checksum(bad, NAME) is None, bad

    # --- verifies and returns the new exe
    folder = fresh_dir(tmp_path, "ok")
    seen = []
    path = updater.download_update(update(), folder, progress=lambda d, t: seen.append((d, t)), fetch=Fake())
    assert path == folder / ".DNAtelier-update-DNAtelier.exe.new" and path.read_bytes() == EXE_BYTES     # PREFIX + the name in the URL
    assert not (folder / ".DNAtelier-update-DNAtelier.exe.part").exists()
    assert seen[-1] == (len(EXE_BYTES), len(EXE_BYTES))

    # --- a checksum mismatch is refused and the file deleted
    folder = fresh_dir(tmp_path, "mismatch")
    with pytest.raises(UpdateError, match="does not match"):
        updater.download_update(update(), folder, fetch=Fake(exe=EXE_BYTES + b"tampered"))
    assert list(folder.iterdir()) == []

    # --- a missing or unreadable checksum is refused (nothing downloaded without one)
    folder = fresh_dir(tmp_path, "nosum")
    fake = Fake()
    with pytest.raises(UpdateError, match="no checksum"):
        updater.download_update(update(sha256_url=""), folder, fetch=fake)
    assert not any(u.endswith(".exe") for u in fake.requests)
    with pytest.raises(UpdateError, match="expected form"):
        updater.download_update(update(), folder, fetch=Fake(checksum="<html>404</html>"))
    assert list(folder.iterdir()) == []

    # --- addresses off GitHub are refused before any request
    folder = fresh_dir(tmp_path, "offgithub")
    for bad in (update(asset_url="https://evil.example.com/DNAtelier.exe"), update(sha256_url="http://github.com/x.sha256")):
        fake = Fake()
        with pytest.raises(UpdateError, match="Refused"):
            updater.download_update(bad, folder, fetch=fake)
        assert fake.requests == []

    # --- a cancelled or failed download leaves no partial file
    folder = fresh_dir(tmp_path, "cancelled")
    stop = threading.Event()
    stop.set()
    with pytest.raises(UpdateError, match="cancelled"):
        updater.download_update(update(), folder, fetch=Fake(), cancel=stop)
    assert list(folder.iterdir()) == []

    def broken(url, timeout=30, sink=None, progress=None, cancel=None):
        if sink is None:
            return DIGEST
        sink.write(b"half")
        raise UpdateError("Could not reach github.com: reset")
    with pytest.raises(UpdateError, match="Could not reach"):
        updater.download_update(update(), folder, fetch=broken)
    assert list(folder.iterdir()) == []

    # --- a missing folder is a readable error
    with pytest.raises(UpdateError, match="Could not write"):
        updater.download_update(update(), tmp_path / "nowhere", fetch=Fake())


def test_15_24_install_swaps_relaunches_and_cleans_up(tmp_path, monkeypatch):
    """A successful install: the new exe replaces the running one (the old kept as .old, a stale .old replaced), the running exe
    is used when frozen, the relaunched child gets a clean PyInstaller environment, and the leftovers are removed later (waiting
    for a held file, never from source)."""
    # --- swaps the files and relaunches
    current, new = installed_in(tmp_path / "swap")
    started = []
    updater._swap(new, current, relaunch=started.append)
    assert current.read_bytes() == b"NEW" and (current.parent / "DNAtelier.exe.old").read_bytes() == b"OLD"
    assert not new.exists() and started == [current]

    # --- replaces a stale old file
    current, new = installed_in(tmp_path / "stale")
    (current.parent / "DNAtelier.exe.old").write_bytes(b"ANCIENT")
    updater._swap(new, current, relaunch=lambda p: None)
    assert (current.parent / "DNAtelier.exe.old").read_bytes() == b"OLD"

    # --- an installed Linux copy swaps in over the AppImage named by $APPIMAGE
    current, new = installed_in(tmp_path / "running")
    with monkeypatch.context() as frozen:
        frozen.setattr(sys, "frozen", True, raising=False)
        frozen.setattr(sys, "platform", "linux")
        frozen.setenv("APPIMAGE", str(current))
        updater.install_update(new, relaunch=lambda p: None)
    assert current.read_bytes() == b"NEW"

    # --- a macOS .app is a folder: swapped as a whole, a stale .old folder replaced
    app, new_app = tmp_path / "Apps" / "DNAtelier.app", tmp_path / "Apps" / "DNAtelier.app.new"
    for folder, text in ((app, b"OLD"), (new_app, b"NEW"), (app.with_name("DNAtelier.app.old"), b"ANCIENT")):
        (folder / "Contents").mkdir(parents=True)
        (folder / "Contents" / "version").write_bytes(text)
    started = []
    updater._swap(new_app, app, relaunch=started.append)
    assert (app / "Contents" / "version").read_bytes() == b"NEW" and not new_app.exists() and started == [app]
    assert (app.with_name("DNAtelier.app.old") / "Contents" / "version").read_bytes() == b"OLD"
    assert updater.cleanup_old(app) is True and not app.with_name("DNAtelier.app.old").exists() and app.is_dir()

    # --- Windows runs the installer silently from the data folder (a downloaded .new is renamed to .exe first), and the
    # download that is left behind is removed at the next start
    installed = tmp_path / "winapp"
    installed.mkdir()
    (installed / "DNAtelier.exe").write_bytes(b"OLD")
    (installed / "unins000.exe").write_bytes(b"x")
    setup = local_dir() / "update" / f"{updater.PREFIX}{project.EXE_NAME}_0_2_0-setup.exe.new"
    setup.parent.mkdir(exist_ok=True)
    setup.write_bytes(b"SETUP")
    spawned = []
    with monkeypatch.context() as win:
        win.setattr(sys, "frozen", True, raising=False)
        win.setattr(sys, "platform", "win32")
        win.setattr(sys, "executable", str(installed / "DNAtelier.exe"))
        win.setattr(updater, "_spawn", lambda args, cwd: spawned.append(args))
        updater.install_update(setup, relaunch=lambda p: pytest.fail("the installer starts the new version"))
        run = setup.with_suffix("")
        assert spawned == [[str(run), "/VERYSILENT", "/SUPPRESSMSGBOXES", "/NORESTART", "/CLOSEAPPLICATIONS", "/RELAUNCH=1"]]
        assert run.read_bytes() == b"SETUP" and not setup.exists() and (installed / "DNAtelier.exe").read_bytes() == b"OLD"
        (setup.parent / f"{updater.PREFIX}{project.EXE_NAME}_0_1_0-setup.exe.part").write_bytes(b"half")
        (installed / "notes.txt").write_bytes(b"mine")
        (installed / f"{project.EXE_NAME}_0_9_0-setup.exe.part").write_bytes(b"theirs")     # not ours: a browser download
        assert updater.cleanup_old() is True
    assert list(setup.parent.iterdir()) == [] and (installed / "notes.txt").exists()
    assert (installed / f"{project.EXE_NAME}_0_9_0-setup.exe.part").exists()

    # --- relaunch hands the child a clean PyInstaller environment
    seen = {}
    with monkeypatch.context() as patch:
        patch.setattr(updater.subprocess, "Popen", lambda args, **kw: seen.update(args=args, **kw))
        patch.setenv("_MEIPASS2", "C:/temp/_MEI1")
        patch.setenv("_PYI_APPLICATION_HOME_DIR", "C:/temp/_MEI1")
        updater.relaunch(tmp_path / "DNAtelier.exe")
    env = seen["env"]
    assert seen["args"] == [str(tmp_path / "DNAtelier.exe")] and env["PYINSTALLER_RESET_ENVIRONMENT"] == "1"
    assert "_MEIPASS2" not in env and not any(k.startswith("_PYI") for k in env)

    # --- cleanup_old deletes the leftovers only
    current, _ = installed_in(tmp_path / "leftovers")
    for suffix in (".old", ".part"):
        (current.parent / ("DNAtelier.exe" + suffix)).write_bytes(b"x")
    assert updater.cleanup_old(current) is True
    assert [p.name for p in current.parent.iterdir()] == ["DNAtelier.exe"] and current.read_bytes() == b"OLD"
    assert updater.cleanup_old(current) is True                          # nothing to do is fine

    # --- does nothing from source, and waits for a held file
    current, _ = installed_in(tmp_path / "held")
    old = current.parent / "DNAtelier.exe.old"
    old.write_bytes(b"x")
    assert updater.cleanup_old() is True and old.exists()                 # not frozen, no exe given: not touched
    real = Path.unlink
    tries = []

    def held(self, missing_ok=False):
        tries.append(1)
        if len(tries) < 3:
            raise PermissionError(13, "in use")
        return real(self, missing_ok=missing_ok)
    with monkeypatch.context() as patch:
        patch.setattr(Path, "unlink", held)
        patch.setattr(updater.time, "sleep", lambda s: None)
        assert updater.cleanup_old(current, wait=60) is True and not old.exists()


def test_15_25_install_refuses_or_rolls_back_leaving_the_old_program(tmp_path, monkeypatch):
    """Install refuses from source and from a portable copy (pointing to the releases page), recognises an installed copy on each
    system, refuses missing files or a file in another folder; when the swap fails (no write access, antivirus that never lets go, new program does not start) the old
    program is kept intact; a briefly held file is retried."""
    # --- refuses from source
    assert not updater.is_frozen()
    _, new = installed_in(tmp_path / "source")
    with pytest.raises(UpdateError, match="source code"):
        updater.install_update(new, relaunch=lambda p: pytest.fail("must not start anything"))
    assert new.read_bytes() == b"NEW"
    assert "source code" in updater.install_blocker()

    # --- a portable copy (not set up by the installer) does not replace itself and says where the new version is
    current, new = installed_in(tmp_path / "portable")
    with monkeypatch.context() as frozen:
        frozen.setattr(sys, "frozen", True, raising=False)
        frozen.setattr(sys, "executable", str(current))
        frozen.delenv("APPIMAGE", raising=False)
        for system in ("win32", "darwin", "linux"):
            frozen.setattr(sys, "platform", system)
            assert updater.installed_copy() is None
            assert "portable" in updater.install_blocker() and project.RELEASES_URL in updater.install_blocker()
            with pytest.raises(UpdateError, match="portable"):
                updater.install_update(new, relaunch=lambda p: pytest.fail("must not start anything"))
    assert current.read_bytes() == b"OLD" and new.read_bytes() == b"NEW"

    # --- an installed copy: Windows has the uninstaller beside the exe, macOS runs from a .app, Linux from an AppImage it can replace
    with monkeypatch.context() as frozen:
        frozen.setattr(sys, "frozen", True, raising=False)
        frozen.setattr(sys, "executable", str(current))
        frozen.setattr(sys, "platform", "win32")
        (current.parent / "unins000.exe").write_bytes(b"x")
        assert updater.installed_copy() == current.resolve() and updater.install_blocker() is None
        (tmp_path / "Apps").mkdir(exist_ok=True)
        frozen.setattr(sys, "platform", "darwin")
        frozen.setattr(sys, "executable", str(tmp_path / "Apps" / "DNAtelier.app" / "Contents" / "MacOS" / "DNAtelier"))
        assert updater.installed_copy() == (tmp_path / "Apps" / "DNAtelier.app").resolve() and updater.install_blocker() is None
        frozen.setattr(sys, "platform", "linux")
        frozen.setenv("APPIMAGE", str(current))
        assert updater.installed_copy() == current and updater.install_blocker() is None
        frozen.setattr(updater.os, "access", lambda path, mode: False)     # a folder it may not write to (a root-owned /opt)
        assert "no write access" in updater.install_blocker()
        frozen.setenv("APPIMAGE", str(tmp_path / "gone.AppImage"))         # the AppImage no longer exists: not an installed copy
        assert updater.installed_copy() is None
    assert updater.download_folder() == local_dir() / "update"   # from source: the local data folder

    # --- refuses missing files and another folder
    current, new = installed_in(tmp_path / "refuse")
    with pytest.raises(UpdateError, match="could not be found"):
        updater._swap(tmp_path / "nothing.exe", current, relaunch=lambda p: None)
    other = tmp_path / "sub"
    other.mkdir()
    (other / "new.exe").write_bytes(b"NEW")
    with pytest.raises(UpdateError, match="same folder"):
        updater._swap(other / "new.exe", current, relaunch=lambda p: None)
    assert current.read_bytes() == b"OLD"
    # the same folder written in another case is the same folder (Windows): the swap goes ahead
    same_case = Path(str(new).upper()) if os.name == "nt" else new
    updater._swap(same_case, current, relaunch=lambda p: None)
    assert current.read_bytes() == b"NEW"

    # --- the new file cannot be moved in: rolled back
    current, new = installed_in(tmp_path / "movein")
    with monkeypatch.context() as patch:
        fail_replace(patch, lambda s, d: s == new)
        with pytest.raises(UpdateError, match="administrator"):
            updater._swap(new, current, relaunch=lambda p: pytest.fail("must not start"))
    assert current.read_bytes() == b"OLD" and new.read_bytes() == b"NEW" and not (current.parent / "DNAtelier.exe.old").exists()

    # --- a folder that cannot be written: retried, then points to the releases page
    current, new = installed_in(tmp_path / "readonly")
    with monkeypatch.context() as patch:
        calls = fail_replace(patch, lambda s, d: s == current)
        with pytest.raises(UpdateError) as e:
            updater._swap(new, current, relaunch=lambda p: None)
    assert project.RELEASES_URL in str(e.value) and "administrator" in str(e.value)
    assert len(calls) == updater.RETRIES
    assert current.read_bytes() == b"OLD" and new.read_bytes() == b"NEW"

    # --- an antivirus holding the file briefly: retried until it lets go
    current, new = installed_in(tmp_path / "antivirus")
    refused = []

    def when(s, d):
        if s == current and len(refused) < 2:
            refused.append(1)
            return True
        return False
    with monkeypatch.context() as patch:
        fail_replace(patch, when)
        updater._swap(new, current, relaunch=lambda p: None)
    assert len(refused) == 2 and current.read_bytes() == b"NEW"

    # --- the new program does not start: rolled back
    current, new = installed_in(tmp_path / "nostart")

    def broken(path):
        raise OSError("not a valid Win32 application")
    with pytest.raises(UpdateError, match="old one was kept"):
        updater._swap(new, current, relaunch=broken)
    assert current.read_bytes() == b"OLD" and new.read_bytes() == b"NEW" and not (current.parent / "DNAtelier.exe.old").exists()


def test_15_26_automatic_check_obeys_the_switches_runs_once_a_day_and_remembers_a_skip(monkeypatch):
    """The automatic check obeys the setting and the project flag, runs at most once a day (also when the clock goes back), and a
    skipped version is remembered and not offered again by the start-up check."""
    # --- the setting and the project flag
    assert updater.check_enabled() and updater.auto_check_due()
    tool_settings.set_value(updater.TOOL, "check", False)
    assert not updater.check_enabled() and not updater.auto_check_due()
    tool_settings.set_value(updater.TOOL, "check", True)
    assert updater.auto_check_due()
    with monkeypatch.context() as patch:
        patch.setattr(project, "UPDATES_ENABLED", False)
        assert not updater.auto_check_due()

    # --- at most once a day
    forget_state()
    now = 1_000_000.0
    assert updater.auto_check_due(now)
    updater.mark_checked(now)
    assert not updater.auto_check_due(now + 60) and not updater.auto_check_due(now + 23 * 3600)
    assert updater.auto_check_due(now + 24 * 3600)
    assert updater.auto_check_due(now - 3600)                             # the clock went back: do not wait for years

    # --- a skipped version is remembered
    forget_state()
    assert updater.skipped_version() == ""
    updater.skip_version("0.2.0")
    assert updater.skipped_version() == "0.2.0"

    # --- the start-up check: offers a new version once a day, never a skipped one (run synchronously, the dialog recorded)
    shown = []
    monkeypatch.setattr(updater, "cleanup_old_in_background", lambda: None)
    monkeypatch.setattr(updater, "check_in_background", lambda got, fetch=None, **kw: got(updater.check("0.1.0", fetch)))
    monkeypatch.setattr(updater, "open_dialog", lambda window, update, **kw: shown.append(update.version))
    now = 2_000_000.0
    forget_state()
    assert updater.startup_check(None, fetch=Fake(release()), now=now) is True and shown == ["0.2.0"]
    assert updater.startup_check(None, fetch=Fake(release()), now=now + 60) is False and shown == ["0.2.0"], "once a day"
    forget_state()
    updater.skip_version("0.2.0")
    assert updater.startup_check(None, fetch=Fake(release()), now=now) is True and shown == ["0.2.0"], "a skipped version is not offered"
    forget_state()
    updater.skip_version("0.1.5")                               # skipping an older version does not hide a newer one
    assert updater.startup_check(None, fetch=Fake(release()), now=now) is True and shown == ["0.2.0", "0.2.0"]


@pytest.mark.skipif(shutil.which("ditto") is None, reason="needs macOS's ditto (the release's own zip is made with it)")
def test_15_28_a_macos_update_zip_is_unpacked_and_swapped_in(tmp_path, monkeypatch):
    """The macOS update arrives as a zip made by ditto: installing it unpacks the .app and swaps it in over the running one, and
    the downloaded zip is removed. Runs only where ditto exists (macOS); elsewhere it is reported as skipped."""
    app = tmp_path / "Apps" / "DNAtelier.app"
    (app / "Contents").mkdir(parents=True)
    (app / "Contents" / "version").write_bytes(b"OLD")
    (tmp_path / "zipsrc" / "DNAtelier.app" / "Contents").mkdir(parents=True)
    (tmp_path / "zipsrc" / "DNAtelier.app" / "Contents" / "version").write_bytes(b"ZIPPED")
    archive = app.parent / f"{updater.PREFIX}{project.EXE_NAME}_0_2_0-macos-arm64.zip.new"
    subprocess.run(["ditto", "-c", "-k", "--keepParent", str(tmp_path / "zipsrc" / "DNAtelier.app"), str(archive)], check=True)
    with monkeypatch.context() as mac:
        mac.setattr(sys, "frozen", True, raising=False)
        mac.setattr(sys, "platform", "darwin")
        mac.setattr(sys, "executable", str(app / "Contents" / "MacOS" / "DNAtelier"))
        updater.install_update(archive, relaunch=lambda p: None)
    assert (app / "Contents" / "version").read_bytes() == b"ZIPPED" and not archive.exists()


def test_15_32_the_daily_ping_sends_the_version_only_with_the_automatic_check_and_never_breaks_it(monkeypatch):
    """The start-up check sends the counter one anonymous ping, the version number and nothing else, at most once a day, only while the
    Updates setting is on, also when GitHub cannot be reached; a manual check sends none; a missing, non-HTTPS or unreachable counter
    is silent and never stops the update check."""
    url = "https://counter.example/ping"
    sent, down = [], []

    class Reply:
        def __enter__(self):
            return self

        def __exit__(self, *exc):
            return False

        def read(self, *a):
            raise AssertionError("the answer of the counter must not be read")

    def fake_urlopen(request, timeout=0):
        if down:
            raise OSError("offline")
        sent.append((request.full_url, request.data, request.get_method(), request.get_header("Content-type")))
        return Reply()
    monkeypatch.setattr(updater.urllib.request, "urlopen", fake_urlopen)

    # --- what one ping is
    monkeypatch.setattr(project, "PING_URL", url)
    assert updater.send_ping() is True
    assert sent == [(url, json.dumps({"v": project.VERSION}).encode(), "POST", "application/json")], "the version number and nothing else"

    # --- no address or a plain-http one: nothing is sent; a counter that cannot be reached: silent
    sent.clear()
    for bad in ("", "http://counter.example/ping", "ftp://counter.example/"):
        monkeypatch.setattr(project, "PING_URL", bad)
        assert updater.send_ping() is False
    assert sent == []
    monkeypatch.setattr(project, "PING_URL", url)
    down.append(1)
    assert updater.send_ping() is False
    down.clear()

    # --- the start-up check: one ping a day, none when the setting is off, one even when GitHub fails
    sent.clear()
    monkeypatch.setattr(updater, "cleanup_old_in_background", lambda: None)
    monkeypatch.setattr(updater, "check_in_background", lambda got, fetch=None, **kw: got(updater.check("0.1.0", fetch)))
    monkeypatch.setattr(updater, "open_dialog", lambda window, update, **kw: None)
    monkeypatch.setattr(updater, "ping_in_background", updater.send_ping)
    now = 3_000_000.0
    assert updater.startup_check(None, fetch=Fake(release()), now=now) is True and len(sent) == 1
    assert updater.startup_check(None, fetch=Fake(release()), now=now + 60) is False and len(sent) == 1, "once a day"
    assert updater.startup_check(None, fetch=Fake(release()), now=now + 25 * 3600) is True and len(sent) == 2
    tool_settings.set_value(updater.TOOL, "check", False)
    assert updater.startup_check(None, fetch=Fake(release()), now=now + 60 * 3600) is False and len(sent) == 2, "setting off"
    tool_settings.set_value(updater.TOOL, "check", True)
    forget_state()
    failing = Fake(error=UpdateError("Could not reach api.github.com: offline"))
    assert updater.startup_check(None, fetch=failing, now=now) is True and len(sent) == 3, "GitHub down: still counted"
    forget_state()
    down.append(1)
    assert updater.startup_check(None, fetch=Fake(release()), now=now) is True and len(sent) == 3, "the counter down: the check goes on"

    # --- the manual menu check sends no ping
    calls = []
    monkeypatch.setattr(updater, "send_ping", lambda: calls.append("ping"))
    monkeypatch.setattr(updater, "show_message", lambda *a, **k: None)
    assert updater.check_now(None, fetch=Fake(release())) is True
    assert calls == []
