# DEprot.upset class

DEprot.upset class

## Slots

- `upset`:

  Ggplot object corresponding to upset plot displaying the overlaps of
  differential proteins between contrasts. Class: `"ANY"`.

- `obs.matrix`:

  Logical matrix indicating all the proteins that are differentially
  expressed at least in a contrast (rows). Columns indicate a specific
  contrast. The logical values indicate whether a protein is found
  differential in a specific contrast (column). Therefore, this table
  can be used to extract the proteins included in a specific overlap.
  Class: `"ANY"`.
