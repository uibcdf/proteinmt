# Independent review of TC5b exchange evidence

**Review material · 28 December 2026.** Start with this page and the
sources below. Save your first answer before opening the example, tests
or worked interpretation. This exercise concerns the scope of published
observations on a loaded structure.

## Source material

- [Neidigh, Fesinmeyer and Andersen (2002)](https://doi.org/10.1038/nsb798).
  Use [Table 1 and the exchange results on p. 426](https://dasher.wustl.edu/chem430/labs/lab-07/nsb-9-425-02.pdf#page=2)
  and the methods on p. 430.
- [BMRB entry 5292](https://bmrb.io/data_library/summary/index.php?bmrbId=5292)
  and its [assignment lists](https://bmrb.io/ftp/pub/bmrb/entry_directories/bmr5292/bmr5292_3.str).
- [PDB 1L2Y](https://www.rcsb.org/structure/1L2Y). Use chain A, model
  IDs 1 and 3, in the [MolSysMT copy](https://git.uibcdf.org/MolI/molsysmt/src/commit/5a481668ffbcc8449a484d61b3b6359f0b124f5a/molsysmt/data/pdb/1l2y.pdb).
  The local file has SHA-256
  `5d1bbb545a312dfff1ae1e64b6d8addecb2f561ddc4011aeb5bee9d1dfcd4438`.

## Questions for the first pass

1. Which individual exchange factors for TC5b can you recover from the
   paragraph about pH* and TFE? Record each source label, scale, value,
   conditions, half-life and uncertainty where available. What can you
   recover about the other protons in the paragraph?
2. For each observation, show the evidence linking it to a deposited
   residue and atom. Record both the source labels and the indices in
   the loaded system. Which conditions apply to the coordinates?
3. How many source observations remain when you use both models?
   What can still be concluded if one measured hydrogen is absent
   from the coordinates, or if two hydrogens share its name?
4. What can these records establish about folding? Give one supported
   conclusion, one unsupported claim and the additional evidence that
   would resolve the latter.

## Regional follow-up

On loaded indices 2 and 0, inspect the structural region containing
the tryptophan with selection `[6, 5, 5, 10]`. Record the full extent
and the selected overlap independently. Which source records can you
locate in each region? Repeat with only group 5 selected. Which
coordinates, boundary evidence and measurements are still available?
Explain the effect of requesting index 2 a second time.

## Comparison

Record references used, manual matches, scripts, elapsed time and
unresolved points. After saving the first pass, repeat with the
checkout report. Keep both answers. Record disagreements and the
evidence that resolves each one. Identify any answer that was easier
or harder to obtain with the report. A second pass on familiar inputs
alone cannot establish a general time saving.
