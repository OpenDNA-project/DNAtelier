"""The website, as scripts/build_site.py assembles it for GitHub Pages: what a visitor clicks must exist, and the download buttons must
carry the release's files (the workflow .github/workflows/site.yml calls the same function)."""
import re
import sys
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import urlsplit

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
import build_site  # noqa: E402

TAG = "v9.9.9"
NAMES = ["DNAtelier_9_9_9-setup.exe", "DNAtelier_9_9_9-macos-arm64.dmg", "DNAtelier_9_9_9-macos-arm64.zip",
         "DNAtelier_9_9_9-macos-x86_64.dmg", "DNAtelier_9_9_9-macos-x86_64.zip", "DNAtelier_9_9_9-linux-x86_64.AppImage", "SHA256SUMS"]


class Links(HTMLParser):
    """Every src, srcset and href of a page, and the download links by system."""
    def __init__(self):
        super().__init__()
        self.urls, self.downloads = [], {}

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        self.urls += [attrs[k] for k in ("src", "srcset", "href") if attrs.get(k)]
        if "data-download" in attrs:
            self.downloads[attrs["data-download"]] = attrs["href"]


def links_of(folder):
    parser = Links()
    parser.feed((folder / "index.html").read_text(encoding="utf-8"))
    return parser


def test_15_41_every_picture_and_guide_link_of_the_site_exists(tmp_path):
    """A screenshot renamed, or a guide heading changed, would leave a broken picture or a link to nowhere on the site."""
    site = build_site.build_site(tmp_path / "site", TAG, NAMES)
    local = [u for u in links_of(site).urls if not urlsplit(u).scheme and not u.startswith("#")]
    assert any(u.startswith("images/") for u in local) and "guide/#chapter-0" in local
    guide = (site / "guide" / "index.html").read_text(encoding="utf-8")
    page = (site / "index.html").read_text(encoding="utf-8")
    for url in local:
        path, _, anchor = url.partition("#")
        target = site / path / "index.html" if path.endswith("/") else site / path
        assert target.is_file(), f"the site links to {url}, which it does not have"
        if anchor:
            assert re.search(rf'id="{re.escape(anchor)}"', guide if path.startswith("guide") else page), f"{url}: no anchor {anchor}"
    for url in (u for u in links_of(site).urls if u.startswith("#")):
        assert f'id="{url[1:]}"' in page, f"the page links to {url}, which it does not have"


def test_15_42_each_download_button_carries_its_systems_file_of_the_release(tmp_path):
    """A button pointing at the wrong system's file (or an old version) would install the wrong program for every visitor."""
    site = build_site.build_site(tmp_path / "site", TAG, NAMES)
    base = f"https://github.com/OpenDNA-project/DNAtelier/releases/download/{TAG}/"
    assert links_of(site).downloads == {"windows": base + "DNAtelier_9_9_9-setup.exe", "mac-arm": base + "DNAtelier_9_9_9-macos-arm64.dmg",
                                        "mac-intel": base + "DNAtelier_9_9_9-macos-x86_64.dmg", "linux": base + "DNAtelier_9_9_9-linux-x86_64.AppImage"}
    assert "Version 9.9.9" in (site / "index.html").read_text(encoding="utf-8")
    preview = build_site.build_site(tmp_path / "preview")   # no release given: the buttons stay on the Releases page
    assert set(links_of(preview).downloads.values()) == {"https://github.com/OpenDNA-project/DNAtelier/releases/latest"}


@pytest.mark.parametrize("missing, system", [("-setup.exe", "Windows"), ("-macos-arm64.dmg", "macOS Apple Silicon"),
                                             ("-macos-x86_64.dmg", "macOS Intel"), (".AppImage", "Linux")])
def test_15_43_a_release_missing_a_systems_file_is_refused(tmp_path, missing, system):
    """Publishing from a release that lacks one system's file would put a dead download button on the site."""
    with pytest.raises(ValueError, match=system):
        build_site.build_site(tmp_path / "site", TAG, [n for n in NAMES if not n.endswith(missing)])
    assert not (tmp_path / "site").exists(), "nothing is written when the release is refused"
