# The checkup runs whole on a temporary copy and nothing reaches the document until the user adds it

The Plasmid Checkup runs its four phases (Annotate, Find Elements, the verdicts, the plasmid checks) on a temporary working copy in memory of the
document's bases and features, never on the document. The user ticks what each proposing phase applies, the map and the sequence draw the copy as it
goes, and Add to Document writes every accepted change in one undo step. We chose this over editing the document phase by phase (many undo steps, a
half-annotated file if the user stops) and over a checkup that reads other names than the features say (the earlier "annotation review", where a
verdict rested on a name the file did not carry): what a verdict reads is a feature of the copy, so what the user accepted is what the verdict says.

## Consequences

- There is no lock: the document can be edited while a checkup runs, and the pane does not follow the edit. Add to Document replays the copy's changes by feature
  number, so a document edited meanwhile can get a change on the wrong feature; a new Run Checkup starts from the document as it is.
- Leaving the file (another file, another record, another file tab) while a checkup runs asks "Cancel the Plasmid Checkup?"; Yes throws the copy away. Closing the pane does
  the same without asking.
- The command line runs the same phases with the defaults (the ticked rows) on an in-memory copy and writes nothing; its answer says which proposals were applied.
