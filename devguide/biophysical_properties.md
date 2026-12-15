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

## Worked comparison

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

A first test should compare synthetic records with reversed direction,
different temperature, missing units, valid zero, censoring and different
reference forms. Document the result under
[benchmark B2](scientific_benchmarks.md#b2-property-and-variant-comparisons).
