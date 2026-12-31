# 51. How much of the selection supports a helix?

[Course index](README.md) · [Next lesson](52_frame_changes.md) · [Study](../../devguide/evidence/structural_evidence.md)

A selection in T4 lysozyme includes a water and repeats one residue.
How many residues can we use for a statement about secondary structure?
Start with a loaded system. Keep the original request for inspection.

```python
import proteinmt as pmt
from devguide.evidence.region_example import load_181l, load_partial_181l

selection = [9, 4, 9, 301]
report = pmt.characterization.get_residue_environment(
    load_181l(), selection=selection, contact_threshold="4 angstroms"
)
summary = pmt.characterization.summarize_structure(report)
frame = summary.for_structure(0)
assert frame.report is report and len(frame.report.rows) == 4
assert frame.excluded_groups == (301,)
chain = frame.for_chain(0)
assert chain.groups == (9, 4) and chain.supported == {"H": 2}
assert chain.coverage == 1 and chain.fraction("H") == 1
(helix,) = chain.clipped
assert helix.groups == tuple(range(2, 11)) and helix.overlap == (4, 9)
assert not chain.sasa_issues and not chain.contact_issues
print(chain.heavy_atom_issues, report.for_group(9).sasa)
```

Both distinct amino acids in this selection lie in the same helix.
Only two of its nine residues enter the fraction. A measured accessible
area of zero at group 9 still counts as a measurement.

## Remove evidence for continuity

Load the PDB without inferring the missing bonds. Keep the two residues
and compare the provider labels to what can be placed on a chain.

```python
partial = pmt.characterization.get_residue_environment(
    load_partial_181l(), selection=[9, 4, 9]
)
limited = pmt.characterization.summarize_structure(partial).for_structure(0).residues
assert limited.assignments == chain.assignments == {"H": 2}
assert limited.supported == {} and limited.coverage == 0
assert limited.fraction("H") is None
assert limited.region_issues == {9: "unassessed_chain", 4: "unassessed_chain"}
```

The raw labels agree across these files. Here the second file leaves
the helix fraction undefined. Inspect `region_issues` before comparing
percentages across files or selections.
