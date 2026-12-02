"""The buttons of the interface: one look and one place for each kind, in every view and dialog, so a hand learns where they are.

- Colour: `primary(b)` (blue) for the button that runs the tool and for the final action; `danger(b)` (red) for one that deletes
  or removes; every other button keeps the platform's own look. The colours are theme.ROLES' "<role>", "_hover", "_pressed",
  "_text"; theme.PressedStyle paints the whole button itself, so it looks the same on Windows, macOS and Linux. A new role is
  four colours in theme.ROLES, its name in theme.BUTTON_ROLES, and a one-line function here.
- Place: `run_row` is the row of settings along the top of a tool, its Run button at the right end; `action_bar` is the bar under
  the results, the status on the left and the final action at the right end; `dialog` colours a button box's buttons.
- Ready: `set_ready(b, ok, why)` enables a button, or greys it with a tooltip that says what is missing.
- Status: `set_status(label, text, level)` writes the status of a tool (the left of its action bar) in the one style of the app:
  "ok" ✓ green, "warn" ? amber, "bad" ✗ red, "info" · grey (LEVELS, theme's status_* colours), no level in the normal text colour.
- Labels: Title Case, as `title_case` writes it (tests/15_app_shell_online_infra/test_project.py checks every button label of app/).
"""
import re
from html import escape

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QHBoxLayout, QLayout

import theme


def set_role(button, role):
    """Give `button` a colour role of theme.BUTTON_ROLES, in bold. Returns the button."""
    assert role in theme.BUTTON_ROLES, role
    button.setProperty("role", role)
    font = button.font()
    font.setBold(True)
    button.setFont(font)
    return button


def primary(button):
    """The blue of the button that runs the tool (Design, Align...) or does the final action (Open Product, Add Selected...)."""
    return set_role(button, "primary")


def danger(button):
    """The red of a button that deletes or removes (Delete, Forget My Login...)."""
    return set_role(button, "danger")


def _add(row, item):
    row.addLayout(item) if isinstance(item, QLayout) else row.addWidget(item)


def set_ready(button, ok, why="", tip=None):
    """Enable `button`, or grey it with `why` (what is missing: "Design a pair first") as its tooltip; its own tooltip comes back
    when it is enabled again. `tip`: a new own tooltip, for a button whose enabled tooltip changes."""
    if tip is not None or button.property("ready_tip") is None:
        button.setProperty("ready_tip", button.toolTip() if tip is None else tip)
    button.setEnabled(bool(ok))
    button.setToolTip(button.property("ready_tip") if ok else why or button.property("ready_tip"))
    return button


# THE marks and colours of a check's level, for status lines and for the checks of the primer list, the cards and the pills:
# {level: (mark, "#rrggbb")} in the current theme
LEVELS = theme.Live({"ok": ("✓", "status_ok"), "warn": ("?", "status_warn"), "bad": ("✗", "status_bad"), "info": ("·", "status_info")})


def status_html(text, level=None):
    """`text` (plain) as rich text in the status style: with a level, its mark and colour; without, as it is; empty stays empty
    (so a caller clearing a problem line can pass its level all the same)."""
    if not text or level not in LEVELS:
        return escape(text or "")
    mark, colour = LEVELS[level]
    return f"<span style='color:{colour}'>{mark} {escape(text)}</span>"


def set_status(label, text, level=None):
    """Write a tool's status line (a QLabel) in the status style of the app (see status_html)."""
    label.setTextFormat(Qt.RichText)
    label.setText(status_html(text, level))
    return label


def run_row(*items, run=None):
    """The top row of a tool: its settings (widgets or layouts) from the left, then the Run button, blue, at the right end."""
    row = QHBoxLayout()
    for item in items:
        _add(row, item)
    row.addStretch()
    if run is not None:
        row.addWidget(primary(run))
    return row


def action_bar(status=None, *others, final=None):
    """The bar under the results: `status` (a label, it takes the room left) on the left, the other buttons, then the final
    action, blue, at the right end."""
    row = QHBoxLayout()
    if status is not None:
        row.addWidget(status, 1)
    else:
        row.addStretch()
    for item in others:
        _add(row, item)
    if final is not None:
        row.addWidget(primary(final))
    return row


def dialog(box):
    """A QDialogButtonBox's accepting button (OK, Save, Apply...) in blue and a destructive one in red; the order stays the
    platform's. Returns the box."""
    for button in box.buttons():
        role = box.buttonRole(button).name   # by name: a QMessageBox's roles are another enum than a QDialogButtonBox's
        if role in ("AcceptRole", "YesRole", "ApplyRole"):
            primary(button)
        elif role == "DestructiveRole":
            danger(button)
    return box


# Small words that stay in lower case inside a label (never the first word): articles, short conjunctions and prepositions.
SMALL_WORDS = {"a", "an", "the", "and", "but", "or", "nor", "as", "at", "by", "for", "in", "of", "on", "per", "to", "via", "vs",
               "from", "with", "into", "onto", "over"}   # not "up" / "off": in Move Up, Turn Off they belong to the verb


def title_case(text):
    """A label (button, menu, window title) in Title Case: every word starts with a capital, but the small words inside it. A word
    that already has a capital or a digit after its first letter (pLannotate, table2asn), a dot or slash before it (.gb, /translation)
    or a dot inside it (hub.txt) is kept."""
    words = re.split(r"(\s+)", text)
    out, first = [], True
    for word in words:
        if word.isspace() or not word:
            out.append(word)
            continue
        i = next((k for k, c in enumerate(word) if c.isalpha()), None)
        if (any(c.isupper() or c.isdigit() for c in word[1:]) or (i is not None and any(c in "./" for c in word[:i]))
                or re.search(r"[a-z]\.[a-z]", word)):
            out.append(word)   # pLannotate, IDs, table2asn; an extension (.gb), a qualifier (/translation), a file (hub.txt)
        elif not first and word.lower().rstrip(".,:;!?…)") in SMALL_WORDS:   # "as…" is still "as"
            out.append(word.lower())
        else:
            out.append(word if i is None else word[:i] + word[i].upper() + word[i + 1:])
        first = False
    return "".join(out)
