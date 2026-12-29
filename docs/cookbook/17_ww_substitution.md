# 17. A single substitution on two models

[Course index](README.md) · [Energy API](../api.md#energy-records-at-one-position) · [Sources and independent checks](../../devguide/evidence/ww_substitution.md)

[Lesson 16](16_pin_ww.md) compared two forms with the same letters.
This study asks a different question. Can one experimental folding ΔΔG
be assigned to a single amino acid replacement, and can you locate
that site on two models of a related structure?

Start with the [molecular setup](README.md#setup) and the local checkout.
We will use the nonglycosylated forms **5** and **5-F** in
[Price et al. (2011), Tables 1 and 2](https://doi.org/10.1073/pnas.1105880108).
The numbers in the names refer to loop length.

## Identify the actual pair

```python
import math

import proteinmt as pmt
import pyunitwizard as puw
from devguide.evidence import pin_ww
from devguide.evidence import ww_substitution as ww

reference, alternate = ww.REFERENCE, ww.ALTERNATE
forms = pmt.variant.compare_forms(reference, alternate)
assert forms.differences == ("sequence",)
assert forms.unresolved == ()
assert len(reference.sequence) == len(alternate.sequence) == 33
print(reference.processing, reference.chemical_state)
```

The study uses labels 6 through 39 with label 17 absent in both
constructs. The gap is shared. It contributes no letter to either
sequence. The [complete sequence rows and expected masses](https://patents.google.com/patent/US8906681B2/en)
are in Tables F and G, entries 187 and 189 and their corresponding ions.
The [source check](../../devguide/evidence/ww_substitution.md#construct-identity)
explains why the last glycine is included.

```python
from Bio.SeqUtils import molecular_weight

proton = puw.quantity(1, "proton_mass", form="pint")
for form, expected in ((reference, 3837.9), (alternate, 3897.9)):
    mass = molecular_weight(form.sequence, seq_type="protein", monoisotopic=True)
    ion = puw.quantity(mass, "Da", form="pint") + proton
    assert round(puw.get_value(ion, to_unit="Da"), 1) == expected
```

These are theoretical singly protonated masses. Agreement checks
the transcription. Mass alone cannot identify a substitution site.

## Which difference belongs to 5-F minus 5?

Table 1 gives a folding ΔG for each construct at 65 °C. Its ΔΔG
column compares glycosylation states. For our pair use the
**C_F coefficient in the middle column of Table 2**. In Equation 1
only the indicator for Phe16 changes between these two rows. The
other two indicators are zero, so all interaction terms vanish.

```python
record = ww.reported_ddg()
assert record.forms == forms
assert record.issues == record.form_issues == ()
assert record.value is record.form_value and record.relation == "="
position = record.reference_position
assert position == 10
assert (reference.sequence[position], alternate.sequence[position]) == ("S", "F")
print(record.conditions)
print(record.reported_value, "±", record.reported_uncertainty)
```

Verify the sign against the printed ΔG values. Keep the fitted
coefficient's own standard error.

```python
g5 = puw.quantity(-0.38, "kcal/mol")
g5_f = puw.quantity(-0.02, "kcal/mol")
assert puw.are_close(record.value, g5_f - g5)
assert math.isclose(puw.get_value(record.value, to_unit="kJ/mol"), 1.50624)
assert math.isclose(puw.get_value(record.uncertainty, to_unit="kJ/mol"), 0.25104)
assert record.uncertainty_definition == "standard error of the fitted coefficient"
```

The positive contrast, **+0.36 ± 0.06 kcal/mol**, indicates less
favorable folding for 5-F under these conditions. The two tables
describe the same measurements. Agreement is an arithmetic check.
The reported regression error cannot be reconstructed by assuming
that the two printed errors in Table 1 are independent.

## Find the site in a loaded molecular system

The [2KCF deposit](https://www.rcsb.org/structure/2KCF) has a longer
loop, two extra residues at the start and a different letter at
label 34. Keep the structural form distinct from the experimental
reference. Ask MolSysMT for the correspondence through ProteinMT.

```python
review = pmt.biophysics.assess_folding_evidence(
    pin_ww.load_2kcf(),
    reference,
    structure_form=pin_ww.STRUCTURE,
    molecule_type="peptide",
    structure_indices=[0, 1],
    selection=[12, 13, 16, 30],
    folding_ddg=[record],
)
assert "sequence" in review.structure_comparison.differences
point = review.for_position(position)
(copy,) = point.placements
assert (copy.group_index, copy.status) == (12, "identical")
assert (copy.site.group_name, copy.site.group_id) == ("SER", "13")
assert review.for_group(12).measured_ddg == (record,)
assert point.predicted_ddg == ()
```

Study label 16, full sequence index 10, PDB residue 13 and MolSysMT
group 12 identify this serine. What happens if you move the lookup
by one position?

```python
for neighbor in (11, 12):
    (placement,) = review.for_position(neighbor).placements
    assert placement.status == "ambiguous" and placement.group_index is None
assert review.for_group(13) is None
assert review.for_group(16).measured_ddg == ()
assert review.environment.for_group(30).status == "substitution"
assert review.for_group(30) is None
```

Group 13 has no unique assignment. Group 16 has a correspondence
but no measurement in the excerpt. Group 30 differs between the
structure and the study reference. That mismatch is independent
of the change between forms 5 and 5-F.

## Count observations once

```python
assert copy.site.environment.regions.counts == {"C": 1, "E": 1}
for model in (0, 1):
    region = review.region_for_group(12, structure_index=model)
    assert region.groups_for(record) == (12,)
    assert region.folding_ddg[0] is record
    print(model, region.region.assignment, region.region.groups)
assert review.folding_ddg == (record,)
```

The local assignment changes from coil to strand between the two
selected models. There is one measured energy contrast. Neither model
is an observation of the folding reaction or of the alternate form.

```bash
python -m devguide.evidence.ww_substitution
```
