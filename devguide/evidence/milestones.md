# Five follow-up studies

**31 December 2026.** The [relative exposure review](phi_exposure.md)
records the first study. The following reviews use the same scientific
scope and the original owner interfaces.

## Disorder panel

The [CAID3 source files](caid_disorder.md#inputs) reproduce the archived
summary. DP03745 has a U, a resolved letter in ProteinMT and an
unsupported input for the [direct V3 check](metapredict_check.md#the-nonstandard-letter-control).
Excluding it leaves 318 proteins, 99,118 labelled positions and 232
proteins with both classes. The [panel reader](disorder_panel.py)
preserves the full input sequence and applies the mask to evaluation.
The [lesson](../../docs/cookbook/28_disorder_panel.md) exercises
the pooled and per-protein denominators separately.

The explicit installed path stopped in DepDigest because the active
environment lacks metapredict 3.1.1. The published Linux source needs
a build. Use the [recorded environment](metapredict_check.md#environment)
in a coordinated Ixtlilton turn, then repeat the fixed control and the
panel in separate fresh processes. The archived results cannot establish
identity with the local checkpoint. The reference and predictions provide
no verified family split. The [provider's training description](https://metapredict.readthedocs.io/en/latest/faq.html)
also leaves potential sequence overlap open. Keep qualification pending.

## Stability archives

The [Zenodo deposit](https://zenodo.org/records/7568094) has SHA-256
`392dbe603b02044d1a33512f1fb61b9f1bd0300a1e08b39b59afe83d14e9f138`.
Its `S669/S669.csv` has SHA-256
`f75a1ca21bbc5d30901332d8d12888f53c600add54a212fad9267fbbc138bd60`.
The [source check](s669_sources.py) matches the 669 direct records by
case-normalized protein and deposited change. All direct estimates and
missing entries agree with the [archived copy](ddg_benchmark.md#archive-identity).
There are 22 decimal differences in the experimental column, at most
4 × 10⁻¹⁶ kcal/mol. The published DDGun discrepancy survives.

The [S461 supplementary archive](https://pmc-oa-opendata.s3.amazonaws.com/PMC9850275.1/btad011_supplementary_data.zip)
has SHA-256 `2b5bd595f64c9bec4265ec6ede6077a3c3554a3e7b936e99f657fb994572b60e`.
Its `S461.xlsx` has SHA-256
`9c1e8574a347535e01ff7092c4ed1a5eab7a9be5d65987418ca5b97a377bc939`.
The 461 ordered keys match the CSV, with a maximum experimental
difference of 4 × 10⁻¹⁶ kcal/mol. The [paper](https://doi.org/10.1093/bioinformatics/btad011)
reports 44 families. The worksheet contains 48 PDB identifiers
and no family assignments. Use the [paired comparison](../../docs/cookbook/29_stability_sources.md)
as an archival control. A verified family roster and independent
development inventory remain necessary for qualification.

## Enzyme records

[Sullivan et al., Table 1](https://doi.org/10.1016/j.jmb.2012.04.025)
reports the reference and the two cases in [lesson 30](../../docs/cookbook/30_enzyme_review.md).
The [article XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC3578383.1/PMC3578383.1.xml)
has SHA-256 `49c779de2f247690834fc7f06369d22e91cde8eeff03909cc500f7e6472cd5f1`.
The [1YPI archive](https://files.rcsb.org/download/1YPI.pdb.gz)
supplies the reference numbering. Chain A labels 11 and 13 correspond
to groups 9 and 11. Its SHA-256 is
`51e143bd543c763645e49e8799ef003a0504ea076bf23675bdc9d5a1a446c910`.

The reference midpoint is 59.1 °C. The two reported differences are
−3.7 and +4.0 K. The specific activities are respectively
`(1.0 ± 0.1) × 10⁴`, `(5 ± 1) × 10³` and `(8.5 ± 0.4) × 10³`
in µmol min⁻¹ mg⁻¹ for the reference and the two candidates.
The lesson uses the ratio of the displayed central values and a
teaching threshold of one. It does not assign a statistical meaning
to the reported uncertainties.

The paper points to supplementary construct sequences. The reviewed
PMC archive lacked the supplement. Treat the PDB as the numbering
reference and keep the candidate sequences unknown. The complete
scope and the strict temperature requirement remain unevaluated.
The attempt IDs label the two published records in this retrospective
exercise. The teaching brief and plan are local declarations.

## Product and component

The [product lesson](../../docs/cookbook/31_peptide_product.md)
uses the [saved PeptideMT assessment](peptide_snapshot.json) and
the [owner readers](reagent_review.py). The two locations point to
one isolated zero. An ambiguous location leaves the other exact.
Withdrawing the whole-product reading makes the requirement unevaluated.
Revising the threshold from seven to eight changes the verdict on
the same observed value of seven. The example uses synthetic data.
Independent confirmation by a PeptideMT reviewer and a real product
record remain open.
