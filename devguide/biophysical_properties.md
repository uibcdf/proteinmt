# Biophysical properties and stability

**Proposed scope.** Interpret a defined property of a protein under stated
conditions. Start with the measurement question. A model name alone
rarely defines a comparable endpoint.

| Observable or proxy | Retain | Refuse the implicit equivalence |
| --- | --- | --- |
| Folding free energy | Thermodynamic states, subtraction convention, temperature, solvent and units | A sequence preference cannot be relabelled as energy |
| Melting or transition temperature | Transition definition, protocol, sample form, reversibility and temperature scale | A temperature shift alone cannot establish a free-energy change |
| Solubility | Equilibrium or assay definition, concentration basis, sample preparation and conditions | Measured concentration, soluble fraction and a classifier score differ |
| Aggregation propensity | Observation window, molecular form, concentration and readout | A local index does not establish a measured rate |
| Disorder or flexibility | Position axis, method, conditions, time or ensemble context where relevant | Missing coordinates and disorder predictions are different evidence |
| Change under a variant | Exact reference and alternate, endpoint, order of subtraction and matched conditions | Association effects require the corresponding partner-specific question |

## Division of work

Use MolSysMT for stored molecular states, coordinate measurements and
existing physicochemical calculations. A simple per-amino-acid propensity
already available there remains there. A model estimating a protein property
from contextual evidence fits ProteinMT. Delegate population-weighted
ensemble and landscape analysis to LandscapeMT, association to BindingMT,
membrane-specific effects to MembraneMT and an integrated developability
decision to ViableMT only within its accepted domain.

## A useful result for a single protein

**Experimental operation · 28 December 2026.** A colleague supplied
scores for a [protein without a database entry](reference_use_cases.md#a-protein-without-a-database-entry).
Use [`review_position_profile`](../docs/api.md#single-sequence-profiles)
to find which original residues have an estimate. The method can have
seen fewer letters than the user supplied, and it can have returned
fewer scores than the number of letters it saw.

[Lesson 11](../docs/cookbook/11_position_profile.md) starts with six
letters. One D was excluded and the other received a zero. The two
possible exclusions yield the same five input letters. Require the
original map whenever the effective input is shorter. Preserve the
scale, method revision, conditions and any uncertainty definition.
An input mismatch at one position can affect a contextual method's
output at other positions, even when the mismatched position has no
score. Retain the saved values in effective order for inspection.

In the [molecular extension](../docs/cookbook/11_position_profile.md#add-a-structure-later)
the same sequence result can be read from two structural copies. An
alignment gap restricts the comparison with one copy. It cannot explain
where a method declined to give an estimate. Inspect the source row and
the molecular placements separately.

The [controls](scientific_benchmarks.md#single-sequence-profile) use
illustrative values. This first operation covers scalar dimensionless
scores and optional uncertainty magnitudes. It performs no sequence
prediction, residue propensity lookup or coordinate assignment.
Physical quantities require a property-specific definition and the
existing PyUnitWizard boundary. A new prediction method requires its
own review.

## Solvent exposure and whole-protein measurements

**31 December 2026 · experimental API.** Start with the
[loaded environment](protein_characterization.md#inspect-residue-accessibility).
Use [`review_exposure`](../docs/api.md#review-solvent-exposure) for a
regional total, the relative exposure of individual groups or the
observed range across a chemical state. The caller chooses and names
the scale. [Lesson 56](../docs/cookbook/56_protein_exposure.md) uses two
entries from a published table. [Lesson 27](../docs/cookbook/27_relative_exposure.md)
uses all the required entries to revisit a previous result.

Ask separately which positions support a comparison between two
models and what remains when requiring coordinate records. Inspect
the [paired denominators](../docs/api.md#compare-exposure-between-models-or-copies).
The measured area, the supplied reference area and the accessible
fraction in an experimental assay would answer different questions.

For an [assay series](../docs/api.md#inspect-a-property-series), keep
the original values, the units used by the study and every incomplete
row. Inspect candidate matches before specifying [measurement pairs](../docs/api.md#pair-two-property-series).
Only compare observations under compatible definitions. Keep the
limits, uncertainty definitions and reuse of controls visible. The
[myoglobin case](../docs/cookbook/60_property_context.md) illustrates
why the assay may remain separate from a loaded structure.

## Review observed folding changes

The [checkout example](protein_families_and_evolution.md#inspect-conserved-residues-on-a-loaded-protein)
keeps three questions separate. How often does the family retain this
amino acid? What surrounds the residue in the available structures? How
did the folded fraction change in a specific comparison? Conservation
may also reflect function or interactions. Even a change in folded
fraction for one substitution cannot show that a position is essential
across substitutions, backgrounds or conditions.

Use [`review_folded_fraction`](../proteinmt/_folding_evidence.py) with two
[`ProteinForm` records](../proteinmt/variant.py), a `Readout` with
endpoint `"folded_fraction"` and scale `"fraction"`, and the two source
`Reading` records. The position requires one difference between two
complete, resolved sequences of equal length. The comparison requires
matching background, processing, chemical state, assay and conditions.
The caller supplies those declarations and the definition of folded.

The result preserves the original records in `contrast`. For compatible
fractions in [0, 1], `delta` is alternate minus reference. With a
study-defined floor `f`, `crosses_below(f)` asks whether
`alternate < f <= reference`. The synthetic values 0.90 and 0.30 give
−0.60 and cross the example floor of 0.50. A measured zero change remains
zero. Missing or incompatible observations give `None` and a list of
`issues`. There is no universal floor.

To review a supplied pair without a structure, run this standard-library
example in the checkout. The short strings stand for synthetic records.
The returned position is zero-based on the reference sequence.

```python
from proteinmt.biophysics import review_folded_fraction
from proteinmt.variant import ProteinForm, Reading, Readout

reference = ProteinForm("r", "ACG", "background", "intact", "state A")
alternate = ProteinForm("a", "ASG", "background", "intact", "state A")
assay = Readout("synthetic", "folded_fraction", "condition A", "fraction")
change = review_folded_fraction(
    reference,
    alternate,
    readout=assay,
    reference_reading=Reading("record.1", "r", assay, 0.9, None),
    alternate_reading=Reading("record.2", "a", assay, 0.3, None),
)
assert change.reference_position == 1
assert change.crosses_below(0.5)
print(f"Change in folded fraction {change.delta:+.2f}")
```

Supply reviewed comparisons through `folding` in `project_family_environment`.
The reference sequence must match the ungapped alignment reference.
Each site retains its own comparisons separately, including issues.
The full list remains available even when no position could be assigned.
The observations concern the declared forms. Placing them on a structure
does not establish that the assay used that molecular preparation. Inferring
a folding rate, a free-energy change or an effect for an unmeasured variant
would require independent evidence.

## Review a reported folding energy change

The [methods review](folding_and_stability.md#free-energy-of-a-single-substitution)
defines the proposed direction for ΔΔG. In the checkout,
[`review_folding_ddg`](../proteinmt/_folding_evidence.py) accepts a
**reported difference** for a named pair of forms. It normalizes the
sign and units to folding, alternate minus reference, in kJ/mol.
The example needs PyUnitWizard and uses a synthetic bound.

```python
import pyunitwizard as puw

from proteinmt.biophysics import review_folding_ddg
from proteinmt.variant import ProteinForm

report = review_folding_ddg(
    ProteinForm("r", "ACG", "background", "intact", "state A"),
    ProteinForm("a", "ASG", "background", "intact", "state A"),
    source="synthetic.1",
    kind="measurement",
    states="F and U as defined by the study",
    conditions="condition A",
    process="unfolding",
    order="alternate_minus_reference",
    value="-1 kcal/mol",
    relation="<",
)
assert report.reported_relation == "<" and report.reported_value == "-1 kcal/mol"
assert report.reference_position == 1 and report.relation == ">"
assert puw.get_value(report.value, to_unit="kJ/mol") == 4.184
```

The source reports an unfolding difference below −1 kcal/mol.
The corresponding folding difference is **above** 4.184 kJ/mol.
Read `relation` with `value`. Only `"="` represents a point value.
Supply `kind="prediction"` for an existing prediction and keep the
method revision with the source. Missing conditions, states, process,
subtraction order or value leave the normalized pair unavailable.
Check `issues` and the original report. Bare numbers, incompatible
dimensions, nonfinite values and a binding endpoint are invalid.

Supply a nonnegative scalar `uncertainty` with energy-per-mole units and
record its meaning in `uncertainty_definition` when known. The magnitude
converts to kJ/mol and retains its sign when a convention changes.
`first.comparison_issues(second)` checks the exact forms, state and
condition labels, evidence type and whether both normalized values are
points. An empty tuple leaves study independence, assay compatibility
and the statistical meaning of the uncertainties for review.

**Whole forms · 29 December 2026.** Read `form_value` with
`form_relation` and `form_issues` for the two fully described forms.
The [Pin WW example](../docs/cookbook/16_pin_ww.md) has identical
letters and a known difference in chemical state. It supports this
comparison while leaving `value` and `reference_position` unavailable.
Use `first.form_comparison_issues(second)` when both reports concern
whole forms. The [API guide](../docs/api.md#two-interpretations-of-a-reported-folding-energy)
lists the requirements for each result.

For a matching family reference, pass the reports as `folding_ddg` to
[`project_family_environment`](protein_families_and_evolution.md#inspect-conserved-residues-on-a-loaded-protein).
Use the [joint review](folding_and_stability.md#trace-an-experiment-on-two-copies)
with or without a family. Folded fractions remain separate in `folding`.

### Review several measurements against one comparison

**29 December 2026.** Use [`review_proteoform_ddg`](../docs/api.md#folding-measurements-for-a-proteoform-pair)
after comparing the exact experimental forms. The [WW review](../docs/cookbook/21_proteoform_ddg.md)
links each reported error to its own experimental contrast. A change
of chemical state can support a whole-form measurement. A separate
pair supports a single-substitution assignment on both sequence axes.
Requiring another study's conditions removes the match. Withholding
the position map alone preserves the whole-form result.

The original `FoldingDDG` remains accessible on each entry, including
one-sided limits and excluded records. A source can lack an uncertainty
or its definition even when the difference is usable. A second model of
the structure adds no independent error estimate.

## Worked comparison

**Experimental operation · 28 December 2026.** Use
[`pmt.biophysics.compare_properties`](../docs/api.md#compare-two-measurements)
when a study supplies one measurement for each of two declared forms.
For a study that already reports the folding difference, use the
[reported-energy review](#review-a-reported-folding-energy-change).
[Lesson 12](../docs/cookbook/12_properties.md) works through the
two-reading example with synthetic records.

Consider an illustrative measured scalar in kJ/mol with reference 10
and alternate 12. With the convention *alternate minus reference* the
difference is +2. If a second report uses *reference minus alternate*
its value of −2 is consistent only after an explicit reversal and a
check of the underlying states. Preserve both original values and the
transform. The sign alone does not say whether a protein is more stable.

If one measurement is reported as less than 12, retain the upper bound.
With the same exact reference, the derived difference is less than 2.
Replacing the limit with 12 would create a spurious point estimate.
A missing reference instead leaves the difference unevaluated.

Two upper limits also leave the difference unevaluated. Each reading
could be arbitrarily far below its own upper limit. In contrast, an
upper limit on the alternate and a lower limit on the reference imply
an upper limit on alternate minus reference. The resulting inequality
is strict if either contributing limit is strict.

### Conditions and uncertainty

The [comparison](../proteinmt/biophysics/_properties.py) checks the
measured form on each side against the requested pair, including the
form ID, sequence and preparation fields. It preserves the declared
differences and unknowns in `forms`. It compares the two complete forms.
Any attribution to a specific change remains a separate question.

Match the study definition and protocol exactly. For an energy,
identify both states and their order in the definition. For a transition
temperature, specify the transition criterion. For molar solubility,
specify the preparation and concentration basis. Include additional
protocol dependencies in the assay identifier. PyUnitWizard handles
conversion to kJ/mol, K or mol/L, respectively. Converting units
cannot reconcile different definitions.

Check `issues` for specific mismatches, including temperature, pH,
buffer, ionic strength, protein concentration, cofactors and elapsed time.
An unknown field on both records still prevents comparison. Inapplicability
requires two explicit declarations. The checks depend on the accuracy of
the supplied protocol identifiers and conditions.

For two point measurements with reported standard uncertainties
`u_ref` and `u_alt`, the variance of the difference is
`u_ref² + u_alt² − 2 r u_ref u_alt`, where `r` is the correlation
between the measurement errors. This expression is unchanged when
the direction of subtraction reverses. With the illustrative 0.3 and
0.4 kJ/mol, an explicit `r = 0` yields 0.5 kJ/mol. An unknown correlation
leaves the combined uncertainty open. The point difference survives.
Check `uncertainty_issues` for this distinction. The operation preserves
the original readings and uncertainty definitions. It does not infer a
correlation, combine replicates or assign a significance level.

## Comparison checklist

1. Match construct, molecular state, assay and endpoint. Check applicable
   pH, temperature, buffer, ionic strength, concentration, cofactors and
   observation window. Preserve unknown and inapplicable separately.
2. Validate dimensions and conversion with PyUnitWizard. Preserve the
   source unit, signed direction, transformations and conversion uncertainty.
3. Identify technical and biological replicates. Declare error model,
   repeated use of shared references and any covariance assumption.
4. Report what can be compared, the effective population and reasons
   for exclusion. A model's uncertainty, measurement error and variability
   between proteins should remain separate.
5. Review changes of conditions as a new question. Extrapolation beyond
   the original domain needs independent evidence.

The [B2 controls](scientific_benchmarks.md#b2-property-and-variant-comparisons)
exercise the signed comparison, named mismatches, unit failures, zero,
censoring and different reference forms. Independent experimental
evaluation remains open.
