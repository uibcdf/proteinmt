# Characterizing a protein in its molecular context

**Checkout study · C1.** A scientist has one protein open in MolSysMT.
Which structural regions intersect the selection? Where does each
region extend beyond the selection? Which boundaries are supported by
assignments on either side, and which remain open because context is
missing? A second copy raises a further question. Does the same region
have comparable coverage and assignments in both copies?

Start with [one loaded protein](#start-from-a-loaded-protein). A family alignment,
external annotation, prediction method and viewer are all optional.
The [experimental interface](public_api_design.md#one-protein-in-context)
should earn its place in a [comparison with existing tools](validation.md#does-the-operation-help-a-scientist).

## What belongs here

| Need | Owner and result |
| --- | --- |
| Read previously reported segments | Sabueso retains the [source annotations](https://git.uibcdf.org/MolI/sabueso/src/commit/c17c91ca8f6e7f08681ed6e0981226236c361b29/devguide/FIELD_PATHS.md#L264) and their references. |
| Select groups, establish correspondence and assign secondary structure from coordinates | MolSysMT supplies the [assignments and axes](https://git.uibcdf.org/MolI/molsysmt/src/commit/fb169fc9a8f5e3cc2cbb0e3827755c1f1c74d772/molsysmt/structure/get_secondary_structure.py#L68). Use its result directly for per-group labels. |
| Establish backbone order and chemical ends | MolSysMT examines [stored backbone connectivity](https://git.uibcdf.org/MolI/molsysmt/src/commit/145e7d3e897d9f5e010e5c10b468cbcda6c8a39a/molsysmt/chemical_states/get_peptide_termini.py#L10) and reports an assessment or a reason for each chain. |
| Measure accessibility on the supplied coordinates | MolSysMT computes [solvent-accessible surface area](https://git.uibcdf.org/MolI/molsysmt/src/commit/721ceb48687d83d63d38fdec15a09ee5a58426ba/molsysmt/physchem/get_sasa.py#L57) (SASA) with all input atoms as possible occluders and checks [residue and coordinate coverage](https://git.uibcdf.org/MolI/molsysmt/src/commit/721ceb48687d83d63d38fdec15a09ee5a58426ba/molsysmt/build/get_residue_chemical_coverage.py#L10). |
| Find contacting groups in one structure | MolSysMT supplies [distinct group pairs](https://git.uibcdf.org/MolI/molsysmt/src/commit/7d59dbccd27ce2d188df9533259d072278a8a6f0/molsysmt/structure/get_contacts.py#L19) from the selected atoms and a distance threshold. |
| Describe the organization of a selected protein region | ProteinMT relates each neighbor to the supported region and protein copy, retaining the requested positions and the evidence for each boundary or gap. |
| Interpret a conformational ensemble | [LandscapeMT](https://git.uibcdf.org/MolI/landscapemt/src/commit/3807806f00b53fb2769acdbf1f404b8888c08d15/README.md) owns state identification, reweighting, populations, kinetics and their uncertainty. |
| Establish domain membership or function | The [family](protein_families_and_evolution.md) and [function](functional_annotation.md) areas need separate supporting evidence. A run of similar assignments alone establishes neither. |
| Judge a structural model or display a region | The proposed ModelMT role covers model assessment. MolSysViewer owns rendering and interaction. |

## Start from a loaded protein

**Checkout example · 27 December 2026.** Use a native MolSysMT system
and MDTraj. This example loads the bundled 181L structure. For a protein
already open in a notebook, pass it directly to `get_structural_regions`
with its own group indices or selection expression. The expected indices
below belong to 181L.

```python
import molsysmt as msm
from proteinmt.characterization import get_structural_regions

files = msm.systems["T4 lysozyme L99A"]
molsys = msm.convert(files["181l.h5msm"], structure_indices=[0])
view = get_structural_regions(molsys, selection=[9, 4, 9])
(helix,) = view.regions
assert helix.assignment == "H" and helix.groups == tuple(range(2, 11))
assert helix.overlap == (4, 9)
assert [p.group_index for p in view.requested_positions] == [9, 4, 9]
assert helix.left.group_index == 1 and helix.right.group_index == 11

# The supplied PDB alone has less evidence for continuity.
partial = msm.convert(files["181l.pdb"], get_missing_bonds=False)
limited = get_structural_regions(partial, selection=[9, 4, 9])
assert limited.assignments[2:11] == view.assignments[2:11]
assert limited.regions == ()
assert limited.requested_positions[0].issue == "unassessed_chain"
print(limited.backbone.unassessed[0].reason)
```

MolSysMT evaluates complete chains containing protein groups in the
chemical state associated with the requested frame. It also computes
simplified DSSP on the complete coordinate context. ProteinMT uses
the supported order to interpret the extent of each run. Both calls
above return the same nine `H` labels. Only the first has a supported
path for those groups. This distinction depends on the connectivity in
these two inputs and the chosen loading options.

| Inspect | Meaning |
| --- | --- |
| `view.backbone.paths` | Ordered groups from assessed chains. A chemical end identifies the terminal amino acid and whether it is free or capped in the stored system. |
| `view.backbone.unassessed` | Chain index, unordered membership and the reason reported by MolSysMT. A different assessed chain remains usable. |
| `view.backbone.chemical_state_index` and `connectivity_completeness` | The selected state and its recorded completeness. An assessed chain alone cannot certify global chemical completeness. |
| `view.regions` | Full groups in path order, distinct overlap and the evidence at each boundary. Check [segment support](#receiving-molsysmt-segments) for cyclic paths. |
| `view.requested_positions` | Original selection order and repetitions. Each entry points into `regions` or gives an issue. |

The default scope is `structure_index=0` and groups in molecules
classified as `protein` by MolSysMT. An unsupported chain has no assumed
order. A recognized chemical end can reflect the extent of a construct
or the available model. Establishing a biological terminus needs separate
evidence. The [two-copy control](#inspect-a-region-in-context) also
shows how to review a deliberately limited path.

## Inspect residue accessibility

**Checkout example · 27 December 2026.** How much surface is accessible
at each position of the helix containing groups 4 and 9? Use the same
loaded system for the region, the chemical evidence and the area.
For areas alone, call `msm.physchem.get_sasa` directly. The
[residue view](../proteinmt/characterization/_residue_environment.py) adds the supported extent,
the requested positions and the limits on interpreting each observation.

```python
import molsysmt as msm
from devguide.evidence.region_example import load_181l
from proteinmt.characterization import get_residue_environment

molsys = load_181l()
view = get_residue_environment(molsys, selection=[9, 4, 9, 301])
asp, glu, repeated, water = view.rows
assert asp is repeated and asp.region is glu.region
assert glu.region.groups == tuple(range(2, 11))
assert glu.region.overlap == (4, 9)
assert water.sasa is None and water.sasa_issue == "not_amino_acid"
assert msm.pyunitwizard.get_value(asp.sasa, to_unit="nm**2") == 0

(helix,) = view.profiles
for residue in helix:
    print(
        residue.group_index,
        residue.group_name,
        residue.group_id,
        residue.sasa,
        residue.heavy_atom_status,
    )
```

The default selection covers the amino acids in molecules classified as
`protein`. Use `molecule_type="peptide"` explicitly for a small protein
classified that way by MolSysMT. Pass an explicit selection to retain
other groups in the answer. Each call reviews a single `structure_index`,
defaulting to 0. Use a native system small enough to assess in memory.

| Inspect | What it tells you |
| --- | --- |
| `view.frame` | Original index, optional structure ID, chemical state and the region report with its backbone evidence. |
| `view.rows` | Requested group order including repetitions. Check `region_issue` and `sasa_issue` separately. A group may have an area without a supported region. |
| `view.profiles` | One profile per intersecting region in `view.frame.regions` order. Each contains the full supported path in order, including positions outside the output selection. An empty selection yields no rows or profiles. |
| `row.sasa` | Area of the atoms actually present, in the units returned by MolSysMT. Zero is a sampled result. An excluded group or a frame outside the reference chemical state has `None` and a reason. |
| `row.heavy_atom_status`, `row.missing_heavy_atoms` and `row.coverage_reasons` | MolSysMT's template comparison and reported limitations. An absent template can leave the missing atom list unknown. Retain the distinction between a missing side-chain atom and a missing backbone assignment. |
| `view.context` | Atom, water and explicit hydrogen counts, box presence, method parameters, reference state and groups with reported missing heavy atoms anywhere in the system. |

The study requests Cartesian Shrake–Rupley areas through MolSysMT's
MDTraj engine with a 1.4 Å probe and 240 points per atom. It ignores
the box and assumes whole molecules in the supplied coordinates. Waters,
other copies and ligands remain in the calculation. Extracting an isolated
protein in MolSysMT changes the question. The
[Collantes area](https://git.uibcdf.org/MolI/molsysmt/src/commit/89bc6544925b42ccbefcb74e528efd67933e2e50/molsysmt/physchem/get_surface_area.py#L10)
and [Janin buried fraction](https://git.uibcdf.org/MolI/molsysmt/src/commit/89bc6544925b42ccbefcb74e528efd67933e2e50/molsysmt/physchem/get_buried_fraction.py#L7)
are reference tables indexed by residue identity. Neither measures
exposure in this structure.

See the [controls](#accessibility-controls) before comparing profiles.
SASA alone establishes no relative burial class, binding role or
stability effect. The calculation cannot establish whether coordinates
were observed or reconstructed.

## Read a regional profile

For a result of `get_residue_environment`, `region_for_group(i)`
retrieves the existing profile through a selected group. The [models
lesson](../docs/cookbook/02_models.md#inspect-the-region-around-one-residue)
uses `series.for_structure(2)` to choose the original index. The
returned `RegionEnvironment` keeps the structure label, chemical
state, surface context and contact threshold. Its `anchor` is the
same residue row returned by `for_group` on that frame.

Use `region.groups` for the path and `region.overlap` for the selected
subset. The corresponding `rows` include unselected context, once per
group in path order. Inspect the two boundaries and `region.bounded`.
An unknown end leaves the available stretch visible. If the chain
cannot be assessed, the [181L exercise](../docs/cookbook/01_regions.md#test-what-the-bonds-establish)
retains the anchor and its measured area with no regional rows.

The [folding review](folding_and_stability.md#regional-scope-of-an-observation)
uses the same profile and limits source placement to the frame's
selection. It needs no extra calls for selection, segments, areas,
distances or contacts.

## Inspect spatial neighbors

Can a residue have different neighbors in two models that agree on
the entire helix? In Trp-Cage, ask which amino acids in the same chain
contact group 4 from outside its helix. Use MolSysMT's group indices
on the loaded system. The two PDB model IDs are 2 and 3.

```python
from proteinmt.characterization import get_residue_environment
from devguide.evidence.series_example import load_pdb_models

models = load_pdb_models(get_missing_bonds=True)
for index in (1, 2):
    view = get_residue_environment(
        models,
        selection=[4],
        structure_index=index,
        molecule_type="peptide",
        contact_threshold="4 angstroms",
    )
    (row,) = view.rows
    assert row.contact_issue is None
    assert row.region.groups == (2, 3, 4, 5, 6, 7)
    outside = [n.group_index for n in row.neighbors if n.relation == "outside_region"]
    print(view.frame.structure_id, outside)
    assert outside == ([1, 8, 15] if index == 1 else [1, 8])
```

Group 15 is within 4 Å of group 4 in model 2 only. The
[distance control](#contact-controls) checks that pair directly.
This threshold is an example. Omit `contact_threshold` to skip contacts.
Supply a finite nonnegative scalar length to request them. The report
stores the threshold in nm and leaves the session's unit policy intact.

MolSysMT checks every atom present in each query residue against **all**
atoms of the supplied system, including explicit hydrogens, other copies,
ligands and waters. Selecting just a Cα still requests the complete
residue. A single atom pair at or below the threshold suffices. The view
omits self contacts and keeps adjacent residues, including bonded
neighbors. As for the area, supply whole molecules in Cartesian
coordinates. The study uses `pbc=False`, even if a box is present.

Every residue in the intersecting profiles gets the same treatment.
`row.neighbors` is a tuple of distinct groups in group-index order. An
empty tuple means no other group met the criterion. A value of `None`
comes with `row.contact_issue`, either `not_requested` or the same
exclusion reason as for the area. Each neighbor retains its identity,
chain, molecule, assignment and atom coverage.

| Relation to the query | Evidence |
| --- | --- |
| `same_region` | The neighbor occurs in the same supported stretch, including any part outside the output selection. |
| `outside_region` | An assigned amino acid on the same molecule and chain lies outside the bounded stretch. It can have the same DSSP label. |
| `other_molecule` or `other_chain` | An amino acid belongs to a different molecule or to another chain of the same molecule. |
| `non_amino_acid` | The group has a known different type, such as a water or terminal cap. |
| `unresolved` | Available identity, assignments or boundaries cannot establish the relationship. The observed contact is retained. |

Use `msm.structure.get_contacts` directly for a contact map. A nearby
group alone establishes no interaction type, interface or functional role.

## Compare residue environments

Does group 4 keep the same neighbors when its entire helix is unchanged?
Use the [comparison study](../proteinmt/characterization/_environment_comparison.py) to compare
Trp-Cage model 3 (query) with model 2 (reference). Both positions in
each pair come from the full chain correspondence. Select only the
query residues you want to inspect.

```python
from proteinmt.characterization import compare_residue_environments
from devguide.evidence.series_example import load_pdb_models

models = load_pdb_models(get_missing_bonds=True)
result = compare_residue_environments(
    models,
    models,
    selection=[4],
    structure_index=2,
    reference_structure_index=1,
    molecule_type="peptide",
    contact_threshold="4 angstroms",
    with_distances=True,
)
(row,) = result.rows
assert result.regions.for_group(4).status == "same"
assert row.counts == {"retained": 7, "lost": 1}
(lost,) = (c for c in row.contacts if c.status == "lost")
assert lost.query_group_index == lost.reference_group_index == 15
assert lost.reference_distance < result.contact_threshold < lost.query_distance
print(lost.reference_distance, lost.query_distance, row.delta_sasa)
```

The minimum distance from GLN 5 to ARG 16 changes from 0.37455 to
0.54195 nm. Both are residues. Their `group_index` values are 4 and 15.
The accessible area of GLN 5 decreases by 0.54794 nm². These are
differences between two supplied models. Their order conveys no timing
or cause.

| Read | Interpretation |
| --- | --- |
| `row.query` and `row.reference` | Original observations with chain, group, region, area and all contacting groups. Inspect the raw rows for waters, caps, ligands and contacts with other copies. |
| `row.delta_sasa` | Query area minus reference area, with units. All supplied atoms contribute to occlusion. Inspect `result.query_context` and `result.reference_context` before attributing a difference to a particular cause. |
| `row.contacts` | One entry per neighboring residue on the chosen chains that appears on either side. `retained` means observed on both, `gained` only in the query and `lost` only in the reference. An empty tuple indicates no such observations. |
| `contact.issue` | A residue with uncertain correspondence or incompatible atoms remains `unresolved`. A missing partner can leave one of the two neighbor indices unknown. |
| `row.issue` | When the selected residue itself lacks comparable evidence, the area difference, contacts and counts are `None`. Raw measurements remain available where supported. |

For different systems or copies, pass one loaded object per side and
specify `chain_index` and `reference_chain_index` whenever the choice
is ambiguous. Use [the full region comparison](#compare-two-loaded-forms)
in `result.regions` to inspect the sequence correspondence and any
unpaired positions. The query selection determines the order of
`result.rows`, including repetitions.

Distances are optional. With `with_distances=True`, MolSysMT returns
[grouped minima](#grouped-distance-controls) for contacting residues.
Each raw neighbor also retains `minimum_atom_pair` on the original atom
axis and `atom_contact_count`. If a contact is absent on one side,
ProteinMT requests the minimum there separately. The default uses
only MolSysMT's binary contacts. See the
[comparison controls](#residue-environment-controls) for the effect of
changing the threshold or atom inventory.

## Compare regions across structures

Does a helical assignment at one position imply that the same stretch
is helical in every structure? Follow a group on a single loaded
system. MolSysMT classifies both small proteins in the
[example](evidence/series_example.py) as `peptide`. Select that type
explicitly to examine their folds. This preserves the source typing and
leaves peptide-specific interpretation to PeptideMT.

```python
from devguide.evidence.series_example import load_example
from proteinmt.characterization import get_structural_regions

models = load_example("Trp-Cage")
series = get_structural_regions(
    models, selection=[4, 1], structure_indices="all", molecule_type="peptide"
)
profile = series.for_group(4)
assert profile.requested == profile.observed == profile.bounded == 38
assert profile.counts == {"H": 38}
assert len(profile.extents) == 5
common = max(profile.extents, key=lambda extent: len(extent.structure_indices))
assert common.groups == tuple(range(2, 8))
assert len(common.structure_indices) == 17
assert series.for_group(1).counts == {"H": 10, "C": 28}
print(common.structure_indices)
```

Use `structure_indices` for a series, even for `[0]`. Use
`structure_index` for a single report. MolSysMT supplies the frame
indices, chemical states, group axes, connectivity and assignments.
It evaluates the selection on each frame. Inspect `series.frames` in
request order, including repetitions. Each report retains the full
assignment context. Keep the series small enough to fit in memory.

The [profile](../proteinmt/characterization/_region_series.py) answers three questions for
one group on one chemical state. If `series.chemical_state_indices`
contains multiple states, choose one with
`series.for_group(4, chemical_state_index=0)`. If MolSysMT cannot
resolve a structure's state, the request fails with its index. A group
must be selected at least once in the state being summarized.

| Question | Denominator | Readout |
| --- | --- | --- |
| How often could the group be placed in a region? | `requested` counts distinct loaded structure indices in the state. | `coverage` equals `observed / requested`. Repeating a frame or group in the query adds no weight. Distinct loaded indices count separately even with identical coordinates. |
| How often was the group helical? | `observed` counts supported regions, including those with open ends. | `fraction("H")` returns zero when other classes alone were observed and `None` when no region was supported. |
| How often did the entire region recur? | `bounded` counts supported regions with evidence at both ends. | Each `extent.structure_indices` lists contributions for the same copy, chain, class and ordered groups. An unresolved end excludes the region from this count. |

Inspect `profile.observations` for the region or the reason it was
unavailable. A group outside a moving selection (`not_selected`), an
unassigned group, an unassessed chain and a group outside supplied
paths remain distinct. When supplying `paths` explicitly, the caller
vouches for the same links across every requested structure and state.

These unweighted counts describe only the loaded sample. Model order
carries no implied time axis. The study makes no assumption of
independent sampling or equilibrium. See the [observed extents and
controls](#checks-across-structures).

## Follow a residue environment across structures

Can a contact persist even when a helix changes its boundaries? Inspect
the 38 Trp-Cage models with the same 4 Å cutoff. Residues 4 and 1
contact in every model. They belong to the same helical stretch in
only ten. All numbers here are original MolSysMT group indices.

```python
from proteinmt.characterization import get_residue_environment
from devguide.evidence.series_example import load_example

models = load_example("Trp-Cage")
series = get_residue_environment(
    models,
    selection=[4],
    molecule_type="peptide",
    structure_indices="all",
    contact_threshold="4 angstroms",
)
profile = series.for_group(4)
assert profile.regions.counts == {"H": 38}
assert profile.conserved_neighbors == (1, 2, 3, 5, 6, 7, 8)
contact = profile.for_neighbor(1)
assert contact.fraction == 1
assert len(contact.same_region_indices) == 10
assert len(contact.outside_region_indices) == 28
assert profile.for_neighbor(15).structure_indices == (1, 19)
print(profile.sasa.mean, profile.sasa.std)
for neighborhood in profile.neighborhoods:
    print(neighborhood.groups, neighborhood.fraction)
```

The same call works on the bundled trajectory. Use
`load_example("chicken villin HP35")` and group 7 to reproduce the
[trajectory control](#residue-environment-series-controls).
For a subset, supply loaded indices such as `structure_indices=[2, 0, 2]`.
Use `series.frames` to inspect the original order, including repetitions.
Each entry has the same rows, region profiles and context as a
[single-structure request](#inspect-residue-accessibility).

| Inspect | Interpretation |
| --- | --- |
| `profile.requested` and `profile.observations` | Each distinct index in the chosen chemical state contributes once, even when the request repeats a residue or structure. Each observation retains its stored ID and raw row. An absent query in a moving selection has `row=None` and reason `not_selected`. |
| `profile.sasa` | Mean, standard deviation, minimum and maximum area, with units and contributing indices and IDs. The standard deviation uses the number of measured areas as divisor. A single measurement gives zero spread. No measurement gives `None`. |
| `profile.contact_structure_indices` | Denominator for all contact and neighborhood fractions. Only selected observations with an assessed query and a known chain and molecule contribute. |
| `profile.contacts` and `profile.for_neighbor(i)` | The list covers observed partners. A lookup also distinguishes an eligible partner never seen (fraction zero) from an excluded partner or unavailable measurement (`None`). The structure indices for each contact separate region membership, contacts outside the region and unresolved membership. |
| `profile.neighborhoods` | Each distinct set of eligible neighbors, its contributing indices, IDs and fraction. A measured empty set is a valid observation. Omit `contact_threshold` to skip contacts and retain exposure and regions. |
| `profile.conserved_neighbors` | Partners within the cutoff on every evaluated structure. Inspect the denominator, particularly for small or changing selections. |

Only amino acids on the same chain and molecular copy with assessed
heavy atoms enter the recurring sets. Inspect `profile.chain_residues.excluded`
for omitted positions when contacts were assessed. Each observation's
`row.neighbors` retains the full measured surroundings, including waters
and other copies. An incomplete query retains its raw area and contacts
where measured, with their exclusion reasons on the observation.
Missing connectivity can leave a contact's region membership unresolved
while the distance criterion remains observable.

The [series study](../proteinmt/characterization/_environment_series.py) uses one loaded
system. Choose a chemical state explicitly if several are present.
Only the reference state supports area and contact measurements here.
The same whole-molecule Cartesian requirement applies throughout, even
for a trajectory with a box. The fractions describe the supplied
structures without time weighting. Leave populations, kinetics and
uncertainty of conformational states to LandscapeMT.

## Trace the contributing structures

Use the loaded `structure_index` to address a structure and
`structure_id` to report its stored label. A label may be absent or
shared by several structures. MolSysMT supplies both fields alongside
the chemical state. ProteinMT keeps them together when it groups the
observations. Use the public getter with the
[MolSysMT correction for composite inputs](https://git.uibcdf.org/MolI/molsysmt/commit/a8a5fedc22e5b29290a5e102c1af16b9e7e31867)
for the 187L control.

```python
from devguide.evidence.series_example import load_pdb_models
from proteinmt.characterization import get_structural_regions

models = load_pdb_models(get_missing_bonds=True)
series = get_structural_regions(
    models, selection=[4], structure_indices=[2, 0, 2], molecule_type="peptide"
)
assert series.structure_indices == (2, 0, 2)
assert series.structure_ids == ("3", "1", "3")
assert series.frames[0].structure_id == "3"
profile = series.for_group(4)
assert profile.requested == 2
assert [obs.structure_id for obs in profile.observations] == ["3", "1"]
for extent in profile.extents:
    print(extent.groups, extent.structure_indices, extent.structure_ids)
```

In this PDB example MolSysMT completes missing bonds on load and reports
partial connectivity. Model 3 contributes the run at 2–7 and model 1 the
run at 1–7. Loading the same file with `get_missing_bonds=False` retains
the labels. Its groups have no assigned molecule type, so both
observations are `outside_paths`. The H5MSM example above supplies
ordered paths and lacks model IDs. Its labels stay `None`.

Treat the file and its loading options as part of the context. A label
alone establishes neither an original deposition number nor a time.
The [trajectory check](#checks-across-structures) uses the same distinction.

## Compare two loaded forms

Do two forms of a protein have the same structural regions? Compare
one chain in each loaded system. The following [checkout example](evidence/comparison_example.py)
uses 181L with free ends and a separately stored model with capped ends.
Their amino acids occupy different group indices.

```python
from proteinmt.characterization import compare_structural_regions
from devguide.evidence.region_example import load_181l, load_capped_model

free, capped = load_181l(), load_capped_model()
result = compare_structural_regions(free, capped)
assert result.counts == {"same": 29}
match = result.for_group(4)
assert match.query.groups == tuple(range(2, 11))
assert match.references[0].groups == tuple(range(3, 12))
assert match.differences == ()
assert result.query_chain.left.reason == "free_n_terminus"
assert result.reference_chain.left.reason == "capped_n_terminus"
```

The [comparison](../proteinmt/characterization/_region_comparison.py) is directional. Each
region on the first chain contributes once. Follow all reference
regions reached by its identical sequence pairs. One query region can
overlap several reference regions. Reverse the systems to count from
the other side. Equal counts in the two directions are incidental.

MolSysMT supplies the complete paths and assignments on each structure
and [invariant pairs](https://git.uibcdf.org/MolI/molsysmt/src/commit/0549a8265695ecddca5084e9dce67346038aad0b/molsysmt/topology/get_invariant_sequence_pairs.py#L92)
on those paths. `result.assignments` retains the original group axes,
the correspondence outcomes and the class comparison at identical
pairs. Inspect `result.query` and `result.reference` for the two
structure indices, chemical states, boundary evidence and assignments.
Indices and chemical state numbers are local to their own systems.

| Region status | Read `match.differences` and `match.issues` |
| --- | --- |
| `same` | The ordered query groups map to one complete reference region with the same class. `differences` is empty. Compare terminal chemistry separately. |
| `changed` | `assignment` indicates a different class at a mapped query position. `extent` indicates different full membership, including a split across several reference runs. Both can occur together. |
| `unresolved` | `differences` is `None`. Review the issues, including unsupported boundaries, missing assignments or positions without an identical partner on either side. Local labels remain available. |

Use `chain_index` and `reference_chain_index` whenever either system
has multiple candidate chains. The structure indices default to 0
independently. Pass `structure_index` and `reference_structure_index`
to change them. A lookup by query group leaves the full correspondence
intact. It returns `None` for a group without a query region and rejects
groups outside the chosen amino-acid chain.

```python
from proteinmt.characterization import compare_structural_regions
from devguide.evidence.region_example import load_1tcd

system, _ = load_1tcd()
copies = compare_structural_regions(
    system, system, chain_index=0, reference_chain_index=1
)
assert copies.counts == {"same": 39, "changed": 11, "unresolved": 1}
assert copies.for_group(77).differences == ("extent",)
assert copies.for_group(204).differences == ("assignment", "extent")
assert copies.for_group(0).issues == ("unpaired_reference",)
assert copies.assignments.unpaired_reference == (248,)
```

**Scope.** Use one linear chain from a single molecular copy per
side. An unassessed chain lacks a supported order. A cyclic chain
would need an established correspondence across its origin. A chain
spanning multiple molecules would combine distinct copies. In these
cases `result.issues` explains why no map was attempted. A limited
alignment budget preserves the owner's
unevaluated result. Gaps, ambiguous pairs and substitutions stay visible
in `result.assignments.positions` when a map was evaluated. This study
describes secondary structure. It cannot establish three-dimensional
equivalence, the [identity of a complete form](variants_and_proteoforms.md#reference-layers)
or a causal effect of a chemical difference.

## Region interpretation

Keep the definition narrow for the first review. Use one specified
assignment scheme and frame. Describe contiguous runs of the same
assigned class along a supported protein sequence path. Preserve the
source scheme, copy, chain, frame, ordered positions, original groups
and observations at each end. Report a change of class, a verified
terminus and an unresolved boundary separately.

- Establish order and continuity through MolSysMT. Consecutive array
  indices or printed residue numbers alone cannot establish continuity.
  Keep chains and copies separate. If continuity is unknown, stop the
  supported extent and report the reason.
- Determine regions in context, then report the requested intersection.
  Two disjoint selections can refer to the same region. A repeated output
  position adds no new region. Keep clipping distinct from a biological
  boundary.
- A missing assignment interrupts support. Preserve an assigned coil,
  an unassigned group and an absent position separately. Missing density
  alone establishes no disorder, deletion or change of structure.
- For comparison, use the owner's supported pairs. Retain unmatched
  positions on both sides and assignment availability separately. An
  unplaced group contributes no disagreement. Distinguish a changed
  assignment at a comparable position from a change in coverage.

Use the [MolSysMT segments](#receiving-molsysmt-segments) directly
when the question concerns a single supported segment. Review the
additional value of profiles, comparisons of complete regions and
the effect of missing evidence separately in ProteinMT.

If a researcher only needs labels or counts, show the MolSysMT example.
Expose a new operation only if the region interpretation resolves a
recurring manual decision or error. Report any missing generic molecular
primitive to MolSysMT.

## Run the molecular control

**Executable with MolSysMT, MDTraj and Biopython.** This baseline uses
a local 1TCD file supplied by MolSysMT. The source digest and expected counts
belong to this fixture. The example checks the owner's public operations
without importing ProteinMT.

```python
from hashlib import sha256
from pathlib import Path

import molsysmt as msm

source = msm.systems["TcTIM"]["1tcd.h5msm"]
digest = "93117e88e3820099800e8fa3ed74b7916d0c15c923f29d2d7867bae49eef03d4"
assert sha256(Path(source).read_bytes()).hexdigest() == digest
molsys = msm.convert(source, structure_indices=[0])
copies = [
    msm.select(molsys, element="group", selection=f"molecule_index=={i}")
    for i in (0, 1)
]
assert [len(groups) for groups in copies] == [248, 249]

labels = msm.structure.get_secondary_structure(molsys, structure_indices=[0])[0]
assert labels[3:10].tolist() == ["C", "E", "E", "E", "E", "E", "C"]
subset = [7, 5, 7, 1]
shown = msm.structure.get_secondary_structure(
    molsys, selection=subset, structure_indices=[0]
)[0]
assert shown.tolist() == labels[subset].tolist() == ["E", "E", "E", "C"]

match = msm.topology.get_invariant_sequence_pairs(
    molsys, molsys, selection=copies[0], reference_selection=copies[1]
)
assert match["status"] == "evaluated"
pairs = match["identical_group_pairs"]
assert len(pairs) == 248
assert len({i for i, j in pairs}) == len({j for i, j in pairs}) == len(pairs)
assert len(set(copies[1]) - {j for i, j in pairs}) == 1
ids = msm.get(molsys, element="group", group_id=True)
assert all(len({ids[g] for g in copy}) == len(copy) for copy in copies)
assert all(ids[i] == ids[j] for i, j in pairs)
eligible = [(i, j) for i, j in pairs if "NA" not in (labels[i], labels[j])]
assert len(eligible) == 248
assert sum(labels[i] == labels[j] for i, j in eligible) == 239
```

**Observed · 27 December 2026.** On Linux with Python 3.14.10, MDTraj
1.11.2, Biopython 1.88 and a local MolSysMT development checkout based on
[`fb169fc9`](https://git.uibcdf.org/MolI/molsysmt/src/commit/fb169fc9a8f5e3cc2cbb0e3827755c1f1c74d772/molsysmt),
this ran with the checkout's [network and model guards](evidence/offline_guard.py).
The input and the two scientific operation files matched that revision.
Other local development changes were present.

The copies contain 248 and 249 represented groups respectively. The
248 identical sequence pairs have 239 matching and 9 differing simplified
assignments. One group in the second copy lacks a partner. The group ID
check is specific to this file. A new system needs its own correspondence
evidence. Agreement of these labels does not establish a functional effect,
model quality or independent biological validation.

## Expected answer for review

In the first copy, groups 4 through 8 carry the same simplified `E` label.
The flanking assignments at groups 3 and 9 are `C`. Given independently
confirmed sequence continuity, a selection of groups 5 and 7 should point
to one region covering 4 through 8, with two requested positions. Removing
support for the middle group in a separate control must prevent a claim of
uninterrupted coverage. Keep a missing flank distinct from a change of class.

The baseline above verifies assignments and correspondence. The follow-up
below checks the interpretation against these expectations. An independent
[answer key and utility review](scientific_benchmarks.md#c1-structural-regions)
remain open.

## Inspect a region in context

**Follow-up · 27 December 2026.** From the checkout, run the
[181L and 1TCD example](evidence/region_example.py) with the dependencies above.
The [tests](evidence/test_structural_regions.py) also use pytest and Pytest Receptor.

```bash
python -m devguide.evidence.region_example
python -m pytest --receptor=llm devguide/evidence/test_structural_regions.py
```

To inspect a single copy in Python, start with the same native MolSysMT
object. Only `load_1tcd` depends on this particular fixture.

```python
from devguide.evidence.region_example import load_1tcd
from proteinmt.characterization import get_structural_regions

molsys, copies = load_1tcd()
view = get_structural_regions(molsys, selection=[7, 5, 7])
first = view.backbone.paths[0].groups
assert first == copies[0]
(region,) = view.regions
assert region.groups == (4, 5, 6, 7, 8) and region.overlap == (5, 7)
assert [p.group_index for p in view.requested_positions] == [7, 5, 7]
assert [p.region_index for p in view.requested_positions] == [0, 0, 0]
assert region.left.group_index == 3 and region.right.group_index == 9

# Withhold evidence for the link between groups 6 and 7 in a separate review.
limited = get_structural_regions(molsys, paths=[first[:7], first[7:]], selection=[5, 7])
left, right = limited.regions
assert left.groups == (4, 5, 6) and right.groups == (7, 8)
assert left.right.reason == right.left.reason == "unknown_continuity"
assert view.assignments == limited.assignments
```

**Optional explicit paths.** The initial 1TCD control checked the C
and N atom axes and all 247 and 248 successive C–N links in the fixture.
The current example delegates continuity to MolSysMT. To limit the
evidence deliberately, pass disjoint ordered sequences of original
protein groups via `paths`. In that mode the caller establishes every
link, `backbone` is `None` and supplied ends stay open. An empty list
supplies no paths. Omitting `paths` uses the owner's assessment.

**How to read the result.** The [study](../proteinmt/characterization/_structural_regions.py)
uses the full system for simplified DSSP at one `structure_index`.
`regions` follows path order. Each `overlap` contains the distinct
requested groups in that region. `requested_positions` retains the
order and repetitions returned by MolSysMT selection. A position with
no region has an issue. It may be `unassigned` within a path,
`outside_paths` or part of an `unassessed_chain`. See also the
[limits for cycles and multiple molecules](#receiving-molsysmt-segments).
An open end reports `unknown_continuity`. The study cannot certify a
biological terminus from a path end.

| Check | Observed |
| --- | --- |
| Full first path, groups 7, 5 and 7 | One `E` region at 4–8, bounded by `C` at 3 and 9. |
| Same frame with link evidence withheld | Two supported extents with open ends facing one another. |
| Second copy, groups 254 and 256 | Separate `E` region at 253–257. |
| Identical pairs from the two complete copies | 239 of 248 pairs agree, 9 differ. Group 248 in copy 1 has no partner. |

Comparison uses only certified identical pairs with assignments on both
sides. Inspect `comparison.positions.pair_status` for each query group.
Pairs lacking an assignment remain separate from unpaired groups. With
no eligible pairs, `agreement` is undefined. This control uses a shared
system and frame. For [separate systems](#compare-two-loaded-forms)
each axis must refer to the corresponding assignment report.

The 16 checks passed under Linux with Python 3.14.10, Pytest Receptor 1.2.2,
[MolSysMT `84f4920b`](https://git.uibcdf.org/MolI/molsysmt/src/commit/84f4920beacccc169ff11ccc67c4c290d0831790/molsysmt)
and the same MDTraj and Biopython versions as the baseline. A child process
ran the example under the [offline guards](evidence/offline_guard.py).
MolSysMT compared topology, coordinates and box before and after the
review. Missing assignments and chain breaks were tested on separate
synthetic inputs. The [family case](reference_use_cases.md#one-family-two-molecular-copies)
still requires a compatible alignment and independent placement evidence.

## Additional controls on loaded systems

**27 December 2026 · Linux · Python 3.14.10.** The follow-up used
[MolSysMT `145e7d3e`](https://git.uibcdf.org/MolI/molsysmt/src/commit/145e7d3e897d9f5e010e5c10b468cbcda6c8a39a/molsysmt)
with the same MDTraj, Biopython and Pytest Receptor versions. The
[example](evidence/region_example.py) and [tests](evidence/test_structural_regions.py)
pin the local inputs by SHA-256. The original 1TCD copy counts and
internal region extents were reproduced using the owner's ordered paths.

| Input or control | Observed |
| --- | --- |
| `181l.h5msm` | One path of 162 groups and 29 runs. The stored N and C ends are free at groups 0 and 161. |
| `181l.pdb` loaded without completing bonds | The owner reported partial connectivity and insufficient stored backbone bonds. No region was inferred from the sorted group population. |
| Separate `t4_lysozyme_L99A.h5msm` model | Both ends are capped. Its ordered amino acids occupy groups 1–162. The caps lie outside the path. |
| 1TCD with group 6 omitted from a separate MolSysMT extraction | Chain 0 was unassessed. Chain 1 retained a supported region at 252–256 on the new group axis. |
| Synthetic cycles | A run crossing the origin remained whole. A uniform cycle had no artificial termini. |

In a separate cross-check, MolSysMT returned the same 162 group names
and IDs in the PDB and H5MSM protein selections. The full DSSP codes on
the H5MSM path matched all 162 positions in the owner's
[stored GROMACS control](https://git.uibcdf.org/MolI/molsysmt/src/commit/145e7d3e897d9f5e010e5c10b468cbcda6c8a39a/tests/scientific_truth/structure/dssp/README.md)
for isolated chain A after normalizing the coil symbol. This comparison
checks assignments. It cannot validate biological termini, coordinate
origin or the usefulness of the region interpretation.

## Receiving MolSysMT segments

**27 December 2026.** The study consumes
`msm.structure.get_secondary_structure_segments` from
[MolSysMT #786](https://git.uibcdf.org/MolI/molsysmt/issues/786) when
available for linear paths with one molecule per path. It requests all
groups on each distinct structure in its associated chemical state.
This supplies both the full assignment axis and the segments in one
call. The protein view retains the requested order, computes overlap
and attaches the terminal residue identified by the chain assessment.
Provider errors and inconsistent axes stop the review.

Inspect `view.segment_source` on a region report or
`view.frame.segment_source` on an environment report. The value
`MolSysMT` identifies the provider route. This route preserves the
owner's abstention on a `cyclic_path`. A path spanning several copies
has no single-copy profile (`multiple_molecules`). Other supported
chains remain usable. The original `checkout` route for earlier revisions
and explicit paths is labeled `ProteinMT` in the package as of
28 December 2026. The [cyclic controls](evidence/test_structural_regions.py)
distinguish the original synthetic paths from a provider abstention.

The direct comparison disabled local grouping on the provider route.
For 181L, its partial PDB, the capped model, 1TCD, 38 Trp-Cage models
and 20 villin frames the two routes agreed across 62 structures,
28,072 group assignments and 490 regions, including boundaries and
selection coverage. This checks agreement between implementations
using the same underlying DSSP and stored paths.

**Development snapshot.** Two isolated runs used MolSysMT
[`721ceb486`](https://git.uibcdf.org/MolI/molsysmt/commit/721ceb48687d83d63d38fdec15a09ee5a58426ba).
The first used the unmodified revision, which predates the segment
operation. The second included the three source files below from the
owner's working tree. Both passed all 218 ProteinMT tests with two
existing 187L structure-attribute warnings. The development snapshot
also ran all 11 examples from the root README under the offline guard.

| File relative to `molsysmt/` | SHA-256 |
| --- | --- |
| `structure/get_secondary_structure_segments.py` | `abbf7d4a4bc1ad54bb7d632ce56b7eebe8cc361138859cfd67d315008c268219` |
| `structure/__init__.py` | `839789b807498eef25954c98a78c8f43e634e4b2745558735b940e9ac5d90e5f` |
| `_private/argdigest/argument/_correspondence_axes.py` | `d541d6787817da325111c6a7bbed5bdf9effa2c5cab78d284b73a28b12b2d5d9` |

**Receiving check · 27 December 2026.** With the
[committed operation](https://git.uibcdf.org/MolI/molsysmt/src/commit/7d59dbccd27ce2d188df9533259d072278a8a6f0/molsysmt/structure/get_secondary_structure_segments.py#L118)
the same 62 structures reproduced all 28,072 assignments and 490 regions
with local grouping disabled. The view checks segment references and
assignment status on the original group axis. It also checks that
`complete` agrees with both boundaries of each reported region.
See the [receiving results](https://git.uibcdf.org/MolI/molsysmt/issues/786#issuecomment-18574)
and [regression tests](evidence/test_structural_regions.py).

## Accessibility controls

**27 December 2026 · Linux · Python 3.14.10.** The
[example](evidence/environment_example.py) and [tests](evidence/test_residue_environment.py)
used an isolated [MolSysMT source tree](https://git.uibcdf.org/MolI/molsysmt/src/commit/89bc6544925b42ccbefcb74e528efd67933e2e50/molsysmt),
MDTraj 1.11.2, PyUnitWizard `0.29.5+5.g4b68ca4` and Pytest Receptor
1.2.2. The [protein](evidence/region_example.py) and
[model](evidence/series_example.py) loaders verify the fixture digests.

```bash
python -m devguide.evidence.environment_example
python -m pytest --receptor=llm devguide/evidence/test_residue_environment.py
```

| Input or change | Observation |
| --- | --- |
| 181L H5MSM, 1,441 atoms including 136 waters | Selection `[9, 4, 9, 301]` yielded four rows and one profile for groups 2–10. ASP 10 (index 9) had 0 nm², GLU 5 (index 4) had 0.34993 nm² and the water had no residue area in this view. |
| Request only group 4 or all protein residues | The same group retained its area. All nine areas in the helix agreed with the full MolSysMT group result. Topology, coordinates and box were unchanged. |
| Extract only the protein with MolSysMT | Group 4 retained its helix and its area became 0.94317 nm². This changes the entire set of nonprotein occluders, so the difference cannot be attributed to water alone. |
| 181L PDB with bond inference disabled | Group 4 retained its `H` label and 0.34993 nm². Stored connectivity was incomplete and its chain remained unassessed. |
| Omit CB or O from group 4 in separate copies | Both omissions appeared in heavy-atom coverage. Removing CB retained `H`. Removing O left `NA` and an open boundary for groups 5–10. Each area describes the remaining atoms. |
| 1TCD before extraction | Selecting `[254, 5, 254]` retained two distinct profiles in path order, groups 4–8 and 253–257. |
| Trp-Cage PDB models 2 and 3, loaded indices 1 and 2 | GLN 5 (index 4) shared the same `H` region at groups 2–7. Its areas were 1.45358 and 0.90564 nm² respectively. |
| Standard units changed to Å and ns | The group 4 result in 181L was 34.99263 Å². Reading it in nm² reproduced the original value and left the session policy intact. |

**Limits.** The chosen [SASA route](https://git.uibcdf.org/MolI/molsysmt/src/commit/89bc6544925b42ccbefcb74e528efd67933e2e50/molsysmt/physchem/get_sasa.py#L188)
uses the reference topology. The study withholds areas on another
chemical state and rejects an unknown structure-to-state association.
Missing atom names depend on template coverage. An empty list of
reported gaps cannot certify that every group was assessed.

**Coordinate conflict.** Setting atom 42 in group 4 to NaN changed
the direct MDTraj-backed area to 1.39914 nm². In a separate copy, NaN
at water atom 1440 left the value apparently unchanged. MolSysMT's
chemical readiness check reported a coordinate conflict in both cases.
The study checks this status for all input atoms before requesting
geometric measurements. [MolSysMT #789](https://git.uibcdf.org/MolI/molsysmt/issues/789)
tracks validation at the SASA operation. These controls check the
integration and interpretation. Independent validation of the area
method and the user review remain open.

**Receiving check · 27 December 2026.** The [MolSysMT correction](https://git.uibcdf.org/MolI/molsysmt/commit/e95ca8775958f15490a0796cf8a6dbd6330b5ec1)
rejected both invalid positions through MDTraj and retained the valid
zero. At [`721ceb486`](https://git.uibcdf.org/MolI/molsysmt/commit/721ceb48687d83d63d38fdec15a09ee5a58426ba)
the same two inputs raised `StructuralInconsistencyError` with the
original structure and atom indices for MDTraj and both native CPU
searches. The native controls used the local extension with SHA-256
`ccc6c90705b87ffd1a0d453fcbbbc0ad92e3221216a751e582ede35831b81fdf`.
Both native searches gave 0.32647 and 0.00446 nm² at groups 4 and 9.
This difference from MDTraj illustrates why a zero at one sampling
density and with one choice of radii cannot establish a burial class.
The study retains the coverage check before DSSP. A separate test
with infinity on an unrequested structure kept the valid one usable.
The [receiving results](https://git.uibcdf.org/MolI/molsysmt/issues/789#issuecomment-18322)
include the direct provider call and the ProteinMT control.

## Contact controls

**27 December 2026.** The [neighborhood tests](evidence/test_residue_contacts.py)
and [residue example](evidence/environment_example.py) used
[MolSysMT `7d59dbccd`](https://git.uibcdf.org/MolI/molsysmt/commit/7d59dbccd27ce2d188df9533259d072278a8a6f0)
with the same local native extension and Python environment as the
[area controls](#accessibility-controls). All group numbers below
are indices in their respective loaded systems.

```bash
python -m pytest --receptor=llm devguide/evidence/test_residue_contacts.py
```

| Input at 4 Å | Observation |
| --- | --- |
| 181L H5MSM, group 9 | Its helix contains neighbors 5, 6, 7, 8 and 10. Groups 11, 100, 144, 147 and 160 lie outside it. The last four also have label `H`. Waters 198, 221 and 248 remain visible. |
| 181L H5MSM, selection `[9, 4, 9, 301]` | All nine rows of the helix agreed with the full MolSysMT group contact map. Selecting only the Cα of group 4 gave its complete residue neighborhood. Topology, coordinates and box were unchanged. |
| 181L PDB without inferred bonds | Group 9 retained the same contacts. Its ten amino acid neighbors had unresolved region membership. A separately supplied fragment 8–10 supported only 8 and 10 as members alongside 9. |
| 181L with CB or O missing from group 4 | Group 5 saw the missing atom in its neighbor's coverage in both cases. The missing O left their region relationship unresolved. |
| Capped model and two copies in 1TCD | Each cap was visible to its terminal residue. In 1TCD groups 8 and 321 each reported the other with its original chain and molecule indices. |
| Trp-Cage PDB models 2 and 3 | The group 4 helix stayed at 2–7. MolSysMT's `get_minimum_distances` on all atoms of groups 4 and 15 gave 0.37455 and 0.54195 nm. Only the first model met the threshold. |

The study requests a single group-pair result from `get_contacts` per
structure, using all eligible query residues against the entire system.
The underlying atom calculation must fit in memory. The pair control
above uses a separate call for one named pair. At this revision
`get_neighbors` rejected group indices for threshold pairs.
[MolSysMT #797](https://git.uibcdf.org/MolI/molsysmt/issues/797) tracks
minimum distances for many group pairs. This view reports presence
only. These checks test the integration with MolSysMT. Independent
validation of the geometry and the user review remain open.

The full study passed 227 tests on `7d59dbccd` with the two existing
187L structure-attribute warnings. All 11 README examples ran offline.
Replaying the contact, environment and region tests on `721ceb486`
passed 52 cases. The check for inconsistent segment reports was
skipped because that revision predates the MolSysMT operation.

## Residue environment controls

**27 December 2026.** The [comparison tests](evidence/test_environment_comparison.py)
used [MolSysMT `cf41abf8e`](https://git.uibcdf.org/MolI/molsysmt/commit/cf41abf8ebc88d30859e352e81f9dbe2341a4d41),
Biopython 1.88 and the [contact control environment](#contact-controls).
The comparison uses the same Cartesian coordinates, whole groups,
reference chemical state requirement and SASA settings on both sides.

```bash
python -m devguide.evidence.environment_example
python -m pytest --receptor=llm devguide/evidence/test_environment_comparison.py
```

**Cutoff sensitivity.** Compare model 3 with model 2 of Trp-Cage, using
group 4 as the query. At each cutoff the signed area change was
−0.54794 nm². The minimum atom distances for the pair 4–15 were
5.41953 and 3.74545 Å in query and reference order.

| Cutoff | Contacts of group 4 | Pair 4–15 |
| --- | --- | --- |
| 3 Å | 5 retained | Outside both neighborhoods |
| 4 Å | 7 retained and 1 lost | Within the reference neighborhood only |
| 6 Å | 12 retained | Within both neighborhoods |

Reversing the 4 Å comparison produced one gain and an area change of
+54.7944 Å² under an Å and ns session policy. The stored coordinates,
topology and unit policy were unchanged. Contact counts describe one
selected residue at a time. A pair can appear from both endpoints.

**Correspondence and support.** Require an identical sequence pair,
assessed heavy atoms and matching atom inventories at each endpoint.
For equal atom counts, MolSysMT checks [unique atom names and elements](https://git.uibcdf.org/MolI/molsysmt/src/commit/cf41abf8ebc88d30859e352e81f9dbe2341a4d41/molsysmt/topology/get_atom_name_correspondence.py#L12).
This check does not certify chemical equivalence or the environment
of the rest of the protein.

| Control | Observation |
| --- | --- |
| 1TCD, chain 0 against chain 1 at 4 Å | Group 8 mapped to 257. It retained nine contacts and gained one with 229, whose reference partner is 478. The contact with group 321 on the other chain remained on the raw row. |
| 1TCD, first position | Group 0 mapped to 249. Reference neighbor 248 had no partner. Its contact was unresolved in both directions. |
| Isolated 181L against the complete loaded system | Group 4 retained eight contacts on its chain. Its area increased by 0.59325 nm². The six waters among its reference neighbors remained visible on that side. |
| 181L against its capped model | Groups 4 and 5 mapped to one another, but differed in explicit atoms. Both areas and neighborhoods remained readable. The study withheld the differences. |
| 181L with CB missing from group 4 | The position and its contact with group 5 remained unresolved. Group 5 retained eleven other contacts. |
| 181L PDB with incomplete connectivity or a limited alignment budget | The query measurements remained available with a reason for the missing comparison. |

For each distinct comparable pair the optional
[MolSysMT minimum](https://git.uibcdf.org/MolI/molsysmt/src/commit/cf41abf8ebc88d30859e352e81f9dbe2341a4d41/molsysmt/structure/get_minimum_distances.py#L8)
uses two flat atom selections. Multiple structures of the same pair
can share one call. Nested selections ask for centers. The
[MolSysMT proposal](https://git.uibcdf.org/MolI/molsysmt/src/commit/cf41abf8ebc88d30859e352e81f9dbe2341a4d41/devguide/pending_proposals/group_minimum_distances.md)
covers many pairs in one call. The study uses the public operation for
individual pairs and leaves contact classification to `get_contacts`.

These controls test integration and the direction of the comparison.
Nearby groups can cross a threshold after a small displacement. No
change establishes an interaction mechanism, affinity or stability effect.

## Grouped distance controls

**Receiving check · 27 December 2026.** After
[MolSysMT #797](https://git.uibcdf.org/MolI/molsysmt/issues/797),
[MolSysMT `5a481668f`](https://git.uibcdf.org/MolI/molsysmt/commit/5a481668ffbcc8449a484d61b3b6359f0b124f5a)
reported the directed Trp-Cage group pair (4, 15), an empty result and
the same pair again for structure indices `[1, 2, 1]` at 4 Å.
`get_neighbors` and `get_group_contacts` agreed on the minimum of
0.37454534 nm for both hits. The detailed report gave one atom pair
within the threshold, with source indices (78, 248).

The [comparison test](evidence/test_environment_comparison.py) requests
groups `[4, 15, 4]` on models 3 and 2. Using grouped distances reduced
the number of separate `get_minimum_distances` calls from 14 to one.
That call recovered 0.54195349 nm on model 3 for the missing contact.
Both directions of the pair share the same measurement. On revisions
without `get_group_contacts`, the comparison still requests the individual
pairs, combining both structures when their system and indices agree.
The call counts describe this selection only.

## Residue environment series controls

**27 December 2026.** The [series tests](evidence/test_environment_series.py)
used [MolSysMT `1749e0149`](https://git.uibcdf.org/MolI/molsysmt/commit/1749e0149031d5d8aca0118d430f69b29f7e5622)
and the same native extension, Python and MDTraj as the
[contact controls](#contact-controls). PyUnitWizard supplies
[quantity-aware means and standard deviations](https://git.uibcdf.org/MolI/pyunitwizard/src/commit/e26492d6eace02d64307b99e214d533be41fffe6/pyunitwizard/utils/numpy/ops.py#L31).
The [example loaders](evidence/series_example.py) verify the two local
inputs by SHA-256. Run from the checkout root.

```bash
python -m devguide.evidence.series_example
python -m pytest --receptor=llm devguide/evidence/test_environment_series.py
```

All areas and all raw contacts at the two positions below agreed with
separate MolSysMT calls spanning all 58 structures. The direct calls
requested a single complete residue on each structure. The profile
route also measured its intersecting region. Both used all supplied
atoms, a 4 Å cutoff and Cartesian coordinates. The villin system
includes 1,254 waters.

| Loaded sample | Query group | SASA mean ± standard deviation (nm²) | SASA range (nm²) | Neighbors present throughout | Distinct neighbor sets |
| --- | --- | --- | --- | --- | --- |
| 38 Trp-Cage models | 4 | 1.21084 ± 0.13711 | 0.86777–1.45610 | 7 | 3 |
| 20 villin HP35 frames | 7 | 0.02468 ± 0.04859 | 0–0.19301 | 13 | 4 |

In Trp-Cage, group 4 had exactly the seven recurring neighbors in
23 models, one extra neighbor at 0 in 13 models, and one extra
neighbor at 15 in models with loaded indices 1 and 19. In villin,
group 7 contacted group 30 only at index 0 and group 36 on the
other 19 frames. Group 4 contacted 7 on every frame, ten times
inside the same region and ten times outside it.

**Denominator checks.** Requesting Trp-Cage PDB indices `[2, 1, 2]`
and groups `[4, 4]` produced two contact measurements. The contact
with group 15 occurred in model ID 2 alone, giving 1/2. A moving
selection over indices `[1, 0, 2, 0]` retained group 4 only at index
0. It contributed one area and one neighborhood. A 0 nm threshold
on indices 1 and 2 gave an empty neighborhood twice. Omitting the
threshold gave no contact observations.

The controls also cover repeated labels on different structures,
incomplete heavy atoms, unresolved chain continuity, chemical states
and an Å session policy. The study retains reports in memory and
measures one distinct structure at a time. Keep the selection and
series small enough for the resident MolSysMT calculations. These
checks assess integration and counting on the loaded sample.
All 248 checkout tests passed with the two existing 187L
structure-attribute warnings. All 11 README examples and the Python
examples on this page ran under the offline guard.

## Checks across structures

**27 December 2026 · Same environment as the loaded-system controls.**
The [series example](evidence/series_example.py) pins both files by
SHA-256. Ranges below are inclusive MolSysMT group indices. All
observations for the two highlighted groups had supported boundaries.

| Loaded system | Group | Helical observations | Helix extents and counts | Nearby group |
| --- | --- | --- | --- | --- |
| Trp-Cage, `1l2y.h5msm`, 38 NMR models | 4 | 38/38 | 1–7 (8), 2–7 (17), 2–6 (2), 2–8 (9), 1–8 (2) | Group 1 had 10 H and 28 C. |
| Chicken villin HP35, `traj_chicken_villin_HP35_solvated.h5`, 20 frames | 7 | 20/20 | 4–11 (5), 7–10 (8), 4–10 (5), 6–11 (1), 7–11 (1) | Group 4 had 10 H and 10 C. |

**Cross-checks.** MolSysMT returned matching group names and IDs for
the 1L2Y PDB and H5MSM. All 760 full DSSP codes in the latter agreed
with the owner's [GROMACS reference](https://git.uibcdf.org/MolI/molsysmt/src/commit/145e7d3e897d9f5e010e5c10b468cbcda6c8a39a/tests/scientific_truth/structure/dssp/1l2y.txt)
after normalizing the coil symbol. For HP35, combining
`chicken_villin_HP35_solvated.h5msm` with
`traj_chicken_villin_HP35_solvated.dcd` reproduced the regions for
groups 7 and 4 on all 20 frames. MolSysMT warned that it dropped a
structure-to-state attribute supplied only by the static input.
This comparison establishes agreement of the selected regions alone.

**[Regression tests](evidence/test_region_series.py).** In Trp-Cage,
requesting `[0, 1, 0]` gave group 1 a helical fraction of 1/2. A
moving selection on models `[1, 0, 2]` included group 4 only on model
0. Coverage was 1/3 and the conditional helical fraction was 1.
In a separate control, a second chemical state lacked stored backbone
bonds. Its helical fraction was undefined. The other state retained
both supported observations. With an unknown state association on
structure 1, a request for `[1, 0]` failed and `[0]` remained usable.
A synthetic control gave five supported regions on seven distinct
structures, only three with known bounds.

**Limits encountered with other inputs.** In the `187L GROMACS`
collection, combining `187l.tpr` and `187l.trr` and extracting the
protein left chain membership unavailable for assessing backbone order.
For `md_1u19.pdb` with `md_1u19.xtc` in the rhodopsin collection,
the owner required a naming convention to disambiguate ASH. No chain
or naming convention was inferred for either control.

**Separate MolSysMT identifier finding.** On `145e7d3e`, set
`files = msm.systems["187L GROMACS"]` and
`m = msm.convert([files["187l.tpr"], files["187l.trr"]])`.
The full `msm.get(m, structure_id=True)` returned `['0', '10', '20']`.
Requesting `msm.get(m, structure_indices=[2, 0, 2], structure_id=True)`
raised `TypeError: only integer scalar arrays can be converted to a scalar index`
instead of returning `['20', '0', '20']`. The protein extraction showed
the same failure. The original series used `structure_index` and
`structure_chemical_state_index`, which returned `[2, 0, 2]` and
`[0, 0, 0]` for that request. These identify positions and states in
the loaded system. They cannot establish the original frame labels.

**Follow-up · 27 December 2026.** The failure also occurred at
`0549a826` with `[0]` and `[2, 0]`. The full list remained readable.
[MolSysMT #784](https://git.uibcdf.org/MolI/molsysmt/issues/784)
holds the reproduction and expected result.

**Receiving check · 27 December 2026.** On
[MolSysMT `27427fe1f`](https://git.uibcdf.org/MolI/molsysmt/commit/27427fe1f65321e17298e529636a8f025ae2efd1),
the [ProteinMT regression](evidence/test_region_series.py) reads indices,
IDs and associated states together via `msm.get`. With either bundled
187L TRR or XTC and its TPR topology, positions `[2, 0, 2]` gave labels
`["20", "0", "20"]` and states `[0, 0, 0]`. Both conversions warned
about velocities supplied only by the static input. The control passed
`paths=()` to retain the observations without assuming a chain order.
Both distinct contributors have unknown regional support. The full ID
list remained unchanged. The [additional merge and export checks](https://git.uibcdf.org/MolI/molsysmt/pulls/785)
are independent of this receiving check.

In a separate test three loaded positions had labels `["007", None, "007"]`.
All three contributed to the same complete extent. A second request for
the same loaded index added no observation.

## Controls comparing two loaded forms

**27 December 2026 · Linux · Python 3.14.10.** The [tests](evidence/test_region_comparison.py)
used an isolated [MolSysMT source tree](https://git.uibcdf.org/MolI/molsysmt/src/commit/0549a8265695ecddca5084e9dce67346038aad0b/molsysmt)
with the same MDTraj, Biopython and Pytest Receptor versions as above.
The [loaders](evidence/region_example.py) check the bundled file digests.

| Input | Observed |
| --- | --- |
| 181L and the capped model | Names and IDs agreed independently for all 162 amino acids. Groups 0–161 mapped to 1–162. All 29 regions matched despite different terminal chemistry. Topology, coordinates, box and structure-to-state associations were unchanged. |
| 181L and the PDB loaded without completing bonds | Both had helical labels at 2–10. The PDB chain had no supported order. The 29 query regions were unresolved and no alignment ran. |
| 1TCD chain 0 against chain 1 | 39 regions matched. Six differed in extent alone and five in both extent and assignment. The first query region mapped to part of a reference run that also included group 248, which lacked a partner. |
| Trp-Cage model 0 against model 1 | One class differed among 20 identical pairs. Two of the five query regions changed. |

In 1TCD all six helical groups at 77–82 map to helical groups at
326–331. The full reference helix continues through 332, whose partner
83 is assigned coil. This accounts for two affected query regions
from one differing pair. Counting changed regions answers a different
question from counting the nine differing pairs.

Separate synthetic controls covered a class change with fixed bounds,
a missing assignment, an ambiguous placement, a substitution and a
chain with two molecule indices. These
checks establish how the study treats the evidence. An independent
region answer key and a review of scientific utility remain open.
