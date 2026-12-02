# Renaming the program

The checklist for the rename planned at 1.0 (openDNA → DNAtelier, the name still to be confirmed). What a user saved must come along on
their first start under the new name; the rest is text.

## 1. One line in `app/project.py` (follows by itself)

```python
NAME = "DNAtelier"
PREVIOUS_NAME = "openDNA"
```

Everything below is read from `project.NAME`, so it changes with no other edit:

- The data folders (`storage.data_dir()`, `storage.local_dir()`: `%APPDATA%\DNAtelier`, `%LOCALAPPDATA%\DNAtelier`). On the first start
  `storage.prepare()` **copies** the previous name's data folder (the old version keeps working) and **moves** its local folder
  (genomes are large). It runs in the window, in the command line and in the installer's `--set-cores` call, whichever comes first.
- The keyring entries (`secret_store.SERVICE`). A secret found only under `PREVIOUS_NAME` is copied to the new name when it is first read.
- The Windows registration (`file_assoc`: ProgID, Capabilities key, RegisteredApplications value, description). The previous name's
  entries are in `file_assoc.LEGACY_NAMES`, so `remove_legacy` deletes them and the start-up question repairs the association once.
- The single-instance pipe, the taskbar identity (AppUserModelID), the NCBI `tool=` value, the User-Agent of web requests, the
  updater's download prefix, the window titles, the exe's file properties (`packaging/openDNA.spec` reads `project.py`).

Keep `PREVIOUS_NAME` for a few releases, then empty it (users still on the previous name then start fresh).

## 2. By hand, in the same change

- `project.EXE_NAME` (the released file name, today `oDNA_beta`), `REPO` if the GitHub repository is renamed (GitHub redirects the old
  address, so the updater of already-installed copies keeps finding the releases).
- `packaging/openDNA.iss`: `AppName`, `AppPublisher`, `DefaultDirName`, `UninstallDisplayIcon`, `OutputBaseFilename`, the task texts.
  **Keep `AppId`**: it is what makes the new installer upgrade the old installation instead of installing a second program. Add an
  `[InstallDelete]` entry for the old `openDNA.exe` in `{app}`, since the upgrade reuses the old install folder.
- `packaging/openDNA.spec` (and its file name, with the CI workflow and `docs/PUBLISHING.md` that call it), `packaging/openDNA.ico`.
- The command-line program `oDNA-cli` (the spec, `cli.py`'s `prog=`, the recipes in `app/agent/skills/`, the tips in `sponsors.py`).
- The user-visible text that says "openDNA" (about 80 strings in `app/`: `grep -rn openDNA app`), the guide, README, PRIVACY, the docs.
  Text only: no behaviour depends on it.
- An entry in `CHANGELOG.md` saying the program was renamed and that settings and primers come along.
- `tests/15_app_shell_online_infra/test_project.py` checks `project.NAME == "openDNA"` (and the test report quotes it): change both.

## 3. Leave as they are (file formats: renaming would orphan users' files)

- The `.oDNA` project extension and its description, the GenBank qualifiers `/OpenDNA_cas9` and `/OpenDNA_tu` and the
  `openDNA-display:` note in saved files. If they are ever renamed, read both names as `cut_sites.CAS9_KEYS` and `units.TU_KEYS` already
  do for OpenGenEdit.
- `tool_settings.FORMAT_KEY` (`openDNA/format` inside `settings.ini`) and the `OPENDNA_DATA_DIR` variable (tests and portable copies use it).

## 4. Check before release

- Start the new build on a profile that has the previous name's folders and keyring entries: primers, settings, recent files, the NCBI
  key, and a downloaded genome are all there; the previous name's folder is unchanged and its local folder is gone.
- Install the new installer over the old installation: one entry in Apps, one exe in the folder, "Open with" names the new program.
