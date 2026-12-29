# 1. Find the whole region behind a selection

[Course index](README.md) · [Next lesson](02_models.md)

**Question.** If I select two residues inside a helix, where does the
helix actually start and end? Use the 181L data supplied by MolSysMT.
For your own system, replace the loading step and choose its group indices.
For a protein, each MolSysMT group here is one residue. The original
zero-based group index can differ from the residue number in the PDB.

## Keep the molecular context

```python
import molsysmt as msm

import proteinmt as pmt

files = msm.systems["T4 lysozyme L99A"]
system = msm.convert(files["181l.h5msm"], structure_indices=[0])
regions = pmt.characterization.get_structural_regions(system, selection=[9, 4, 9])
site = regions.for_group(9)
helix = site.region
assert site.group_index == 9 and site.issue is None
assert regions.for_group(4).region is helix
print(helix.assignment, helix.groups, helix.overlap)
assert helix.assignment == "H" and helix.groups == tuple(range(2, 11))
assert helix.overlap == (4, 9)
assert [site.group_index for site in regions.requested_positions] == [9, 4, 9]
```

One helix runs from group 2 through 10. Its overlap with the selection
has two distinct residues. The requested view still has three entries,
in the order you asked for. Use the region for an extent and the
requested view for a row-by-row comparison with your input. Try
`regions.for_group(2)`. Although this group belongs to the helix,
it falls outside the selection, so the lookup raises `ValueError`.

## Test what the bonds establish

```python
partial = msm.convert(files["181l.pdb"], get_missing_bonds=False)
environment = pmt.characterization.get_residue_environment(partial, selection=[9, 4, 9])
limited = environment.frame
assert limited.assignments[2:11] == regions.assignments[2:11]
assert limited.regions == ()
assert limited.for_group(9).region is None
assert limited.for_group(9).issue == "unassessed_chain"
local = environment.region_for_group(4)
assert local.issue == "unassessed_chain" and local.rows == ()
assert local.anchor.sasa is not None
print(limited.backbone.unassessed[0].reason)
```

The labels agree. The second input lacks the evidence of continuity
needed for this interpretation. Group 4 still has an accessible area
in the supplied coordinates. Its empty regional profile leaves the
extent of the helix unresolved.

## Compare two copies

```python
copies = msm.convert(msm.systems["TcTIM"]["1tcd.h5msm"], structure_indices=[0])
comparison = pmt.characterization.compare_structural_regions(
    copies, copies, chain_index=0, reference_chain_index=1
)
assert comparison.counts == {"same": 39, "changed": 11, "unresolved": 1}
assert comparison.for_group(77).differences == ("extent",)
assert comparison.assignments.unpaired_reference == (248,)

# Reuse the correspondence to check the labels on both original axes.
labels = pmt.characterization.compare_assignments(
    comparison.query,
    comparison.assignments.positions,
    reference_report=comparison.reference,
)
assert labels == comparison.assignments
assert any(query == 77 for query, reference in labels.matching)
```

**Try it.** Inspect group 204 in the query. Its assignment and extent
both change. Group 77 illustrates why comparing only residue labels
can miss a boundary change. Then compare the [capped and uncapped
forms](../../devguide/protein_characterization.md#compare-two-loaded-forms).
Their corresponding regions can have different group indices.

**Reproduce C1 and M1.** Run these from the checkout to inspect both
systems and the counterexamples.

```bash
python -m devguide.evidence.region_example
python -m devguide.evidence.comparison_example
```
