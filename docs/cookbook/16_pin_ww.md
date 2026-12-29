# 16. One sequence, two chemical forms

[Course index](README.md) · [Energy API](../api.md#two-interpretations-of-a-reported-folding-energy) · [Sources and review questions](../../devguide/evidence/pin_ww.md)

Can two proteins with identical amino acid sequences have a measured
folding ΔΔG? What should appear when you select the modified residue
in a structure?

Use the [molecular setup](README.md#setup) from the checkout.
[Price et al., Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC2965790/)
reports a comparison of Pin WW with 30g. Both constructs have free
termini. The second carries one N-linked GlcNAc on Asn30.
[Supporting Table S1](https://doi.org/10.1021/ja106896t.s001) numbers
the 34 residues from 6 through 39.

## Identify the measured forms

```python
import math
import proteinmt as pmt
import pyunitwizard as puw
from devguide.evidence import pin_ww

reference, alternate = pin_ww.REFERENCE, pin_ww.ALTERNATE
forms = pmt.variant.compare_forms(reference, alternate)
assert forms.differences == ("chemical_state",)
assert forms.unresolved == ()
position = 30 - 6
assert reference.sequence[position] == alternate.sequence[position] == "N"
print(reference.chemical_state, alternate.chemical_state)
```

## Read the measured column

Use the measured folding difference at 55 °C, with 30g minus Pin WW.
The neighboring prediction column in the paper uses another temperature
convention. The [supplement](https://doi.org/10.1021/ja106896t.s001),
Figure S42, identifies the solution for these two CD measurements.

```python
energy = pin_ww.reported_ddg()
assert energy.kind == "measurement" and energy.forms == forms
assert energy.form_issues == () and energy.form_relation == "="
assert energy.uncertainty_definition == "standard error"


def in_kj(quantity):
    return puw.get_value(quantity, to_unit="kJ/mol")


assert math.isclose(in_kj(energy.form_value), -0.50208)
assert math.isclose(in_kj(energy.uncertainty), 0.29288)
print(energy.conditions)
print(energy.reported_value, "±", energy.reported_uncertainty)
```

The paper reports **−0.12 ± 0.07 kcal/mol**. This gives approximately
**−0.50 ± 0.29 kJ/mol**. The negative point estimate indicates more
favorable folding for 30g under these conditions. The ± term is a
standard error. It does not by itself specify a confidence interval.

## Check the printed precision

What do you get if you subtract the two printed ΔG values instead?

```python
left = puw.quantity(-0.25, "kcal/mol")
right = puw.quantity(-0.36, "kcal/mol")
difference = puw.get_value(right - left, to_unit="kcal/mol")
reported = puw.get_value(energy.form_value, to_unit="kcal/mol")
assert math.isclose(difference, -0.11)
assert math.isclose(abs(difference - reported), 0.01)
```

If all three values were rounded to the nearest 0.01 kcal/mol, each
could differ from its unrounded value by up to 0.005 kcal/mol. The
observed discrepancy fits within the combined 0.015 kcal/mol rounding
allowance. This check cannot recover the original fits. Keep the
reported difference and its own standard error. [Lesson 12](12_properties.md)
explains what would be needed to propagate two separate uncertainties.

## Decide which question has an answer

```python
assert energy.issues == ("same_sequence", "different_chemical_state")
assert energy.reference_position is None
assert energy.value is energy.relation is None

from devguide.evidence import tc10b_ddg

other_study = tc10b_ddg.reported_ddg()
assert other_study.reference_position == 13
assert other_study.form_issues == ("unknown_processing", "unknown_chemical_state")
assert other_study.form_value is None
```

Pin WW has a documented chemical contrast with no amino acid replacement.
In the [TC10b example](05_folding.md#trace-a-reported-equilibrium-energy)
the substitution has a position, but the form descriptions are incomplete.
Neither observation supports a normalized single-substitution value.

## Locate Asn30 on a different structural preparation

[2KCF](https://www.rcsb.org/structure/2KCF) contains two extra residues
at the start of chain A. The deposit also has Trp where the experimental
construct has Phe at label 34. Follow the group assignments returned
by MolSysMT. Check both residues before interpreting the energy.

```python
review = pmt.biophysics.assess_folding_evidence(
    pin_ww.load_2kcf(),
    reference,
    structure_form=pin_ww.STRUCTURE,
    molecule_type="peptide",
    selection=[0, 26, 30],
    structure_indices=[0, 1],
    folding_ddg=[energy],
)
site = review.environment.for_group(26)
assert (site.group_name, site.group_id) == ("ASN", "27")
assert site.reference_position == position and site.status == "identical"
assert review.environment.for_group(0).status == "unpaired_group"
assert review.environment.for_group(30).status == "substitution"
assert review.for_group(30) is None
assert review.for_group(26).folding_ddg == ()
assert review.folding_ddg == (energy,)
```

Study label 30, complete sequence position 24, PDB residue 27 and
MolSysMT group 26 all identify the same asparagine. Its location comes
from the study and the sequence correspondence. The structure supplies
context. The reported energy belongs to the pair of experimental forms
and appears once across both models.

```bash
python -m devguide.evidence.pin_ww
```
