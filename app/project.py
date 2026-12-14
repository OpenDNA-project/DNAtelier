"""What the program says about itself, in one place (the welcome screen, About, the update check, the issue links all read it).

Change a value here, not in the places that show it. VERSION must equal the version in core/Cargo.toml and core/pyproject.toml
(tests/15_app_shell_online_infra/test_project.py checks it).
"""
NAME = "DNAtelier"   # also the data folders, the keyring entries and the Windows registration
# The name before NAME, while users of it may still upgrade: its data folders and keyring entries are brought to NAME's at start
# (storage.prepare, secret_store.load). Empty: nothing to bring.
PREVIOUS_NAME = ""
# The file name of the released downloads (EXE_NAME_<version>-setup.exe and the like, see updater.release_asset).
EXE_NAME = "DNAtelier"
VERSION = "0.9.16"
AUTHOR = "Antoine Champie"
CONTACT_EMAIL = "opendnaproject@gmail.com"   # the project-only address (empty: not shown)
REPO = "OpenDNA-project/DNAtelier"   # owner/name on GitHub
REPO_URL = f"https://github.com/{REPO}"
RELEASES_URL = f"{REPO_URL}/releases"
ISSUES_URL = f"{REPO_URL}/issues"
# The website (site/, published by .github/workflows/site.yml): downloads, features and the guide. The program sends people there;
# only bug reports and feature requests go to GitHub (ISSUES_URL).
WEBSITE_URL = "https://opendna-project.github.io/DNAtelier/"
LATEST_RELEASE_API = f"https://api.github.com/repos/{REPO}/releases/latest"
# The program looks for newer versions and offers to install them only when this is True. On since 0.7.0, when the repository became
# public (a private repository's releases cannot be read without a login).
UPDATES_ENABLED = True
# The daily counter (worker/README.md): the automatic start-up check sends it one anonymous ping, the version number only. Empty: no ping.
PING_URL = "https://dnatelier-count.dnatelier.workers.dev"
# File extensions the program opens (File > Open, "Open with", the file-type association).
FILE_TYPES = {
    ".gb": "GenBank file", ".gbk": "GenBank file", ".gbff": "GenBank file", ".genbank": "GenBank file", ".ape": "GenBank file", ".embl": "EMBL file",
    ".dna": ".dna file",
    ".fa": "FASTA file", ".fasta": "FASTA file", ".fna": "FASTA file", ".fas": "FASTA file",
    ".dnatelier": "DNAtelier project",
}
