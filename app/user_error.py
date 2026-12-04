"""The one error class for a mistake the user (or the agent sending a command) can fix: its message is shown as it is, with no
traceback. Everything else is a bug of ours, and must come out as a traceback, so that the window's reporter (`feedback.py`)
offers to send it as a GitHub issue instead of dressing it up as the sender's mistake.

It is a `ValueError` so that the compute modules can raise it where they used to raise `ValueError` with a sentence for the
user, and every panel that catches `ValueError` around them keeps working unchanged."""


class UserError(ValueError):
    pass
