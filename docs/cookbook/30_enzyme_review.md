# 30. Which requirements can a historical enzyme study answer?

[Course index](README.md) · [Design API](../api.md#design) · [Study notes](../../devguide/evidence/milestones.md#enzyme-records)

Read two published comparisons from [Sullivan et al., Table 1](https://doi.org/10.1016/j.jmb.2012.04.025)
on yeast triosephosphate isomerase. The study supplies transition
temperatures and specific activities. Use a retrospective teaching
brief to see which claims the measurements support.

## Check the numbering reference

The authors refer to 1YPI. Use MolSysMT to recover the original chain
and residue labels. The PDB starts at label 2. Its chain supplies the
numbering reference for the exercise.

```python
from pathlib import Path
import molsysmt as msm
import proteinmt as pmt
import pyunitwizard as puw
from devguide.evidence import region_example

path = region_example.verified_path(
    Path(region_example.__file__).with_name("1ypi.pdb.gz"),
    "51e143bd543c763645e49e8799ef003a0504ea076bf23675bdc9d5a1a446c910",
)
system = msm.convert(path, get_missing_bonds=True)
groups = msm.select(
    system, element="group", selection="chain_index==0 and group_type=='amino acid'"
)
sequence = msm.convert(system, to_form="string:amino_acids_1", group_indices=groups)
assert len(sequence) == 247
assert msm.get(
    system, element="group", selection=[9, 11], group_id=True, group_name=True
) == [["11", "13"], ["PHE", "LEU"]]
```

## Declare the question and the historical records

The teaching interval covers the original labels 11 through 13.
Ask for a nonnegative change in the reported transition midpoint
and at least the parent activity on the reported central values.
The interval and thresholds belong to the exercise. The paper's
supplement is needed to verify the full experimental sequences.

```python
d, v, b = pmt.design, pmt.variant, pmt.biophysics
parent = v.ProteinForm("TIM:reference", sequence, "yeast TIM", None, None)
conditions = b.AssayConditions(
    ph=8,
    buffer="100 mM potassium phosphate and 300 mM NaCl",
    concentration="14 micromolar",
)
thermal = d.PropertyRequirement(
    requirement_id="midpoint",
    criterion="at_least",
    threshold="0 K",
    endpoint="transition_temperature",
    assay="Table 1 CD 222 nm",
    definition="T1/2",
    conditions=conditions,
)
activity = v.Readout(
    "Table 1", "specific activity", "reported study conditions", "parent ratio"
)
brief = d.DesignBrief(
    "TIM:exercise",
    "Review published comparisons",
    parent,
    (
        d.DesignRequirement("scope", "within_region", region=(9, 12)),
        thermal,
        d.DesignRequirement("activity", "at_least", activity, threshold=1),
    ),
)
attempts = tuple(
    d.DesignAttempt(
        attempt_id=label,
        brief_id=brief.brief_id,
        plan_id="Table 1 review",
        source="doi:10.1016/j.jmb.2012.04.025 Table 1",
        outcome="candidate",
        candidate_id=label,
    )
    for label in ("F11W", "L13M")
)
```

## Keep the measured difference and the evidence gaps visible

Use the printed temperatures and activity readings. The ratios use the
published point values. Check the measurement conditions before using
the temperature contrasts. A missing assay field stays unknown.

```python
def midpoint(form, value):
    return b.PropertyReading(
        source=form.form_id + ":Table 1",
        form=form,
        assay=thermal.assay,
        endpoint=thermal.endpoint,
        definition=thermal.definition,
        conditions=conditions,
        value=puw.quantity(value, "degC"),
    )


baseline = midpoint(parent, 59.1)
for label, temperature, activity_value in (("F11W", 55.4, 5000), ("L13M", 63.1, 8500)):
    form = v.ProteinForm("TIM:" + label, None, parent.background, None, None)
    candidate = d.DesignCandidate(label, form, parent)
    contrast = b.compare_properties(
        parent,
        form,
        reference_reading=baseline,
        alternate_reading=midpoint(form, temperature),
    )
    reading = v.Reading(
        label + ":activity", form.form_id, activity, activity_value / 10000, None
    )
    result = d.assess_design(
        candidate,
        brief=brief,
        attempts=attempts,
        evidence={
            "scope": v.compare_proteoforms(parent, form),
            "midpoint": contrast,
            "activity": v.review_observation(form, activity, reading),
        },
    )
    assert result.attempts == attempts
    assert [r.status for r in result.requirements] == [
        "unevaluated",
        "unevaluated",
        "violated",
    ]
    assert "unknown_sequence" in result.requirements[0].checks[0].issues
    assert "reference_unknown_ionic_strength" in contrast.issues
    print(label, temperature - 59.1, reading.value)
```

The printed midpoint differences are −3.7 and +4.0 K. The strict
comparison leaves both unresolved because the full condition record
is incomplete. The activity result concerns the central values alone.
The reported errors remain important when interpreting whether activity
was retained. The original labels locate the reported changes on the
reference. Full sequence evidence is needed to audit the interval.
