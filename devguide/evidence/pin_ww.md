# One Pin WW sequence and two measured chemical forms

**29 December 2026 · V1, V3, M1 and B2.** This is a transcription,
unit and correspondence check on one published comparison. Independent
scientific review remains open.

## Before opening the results

Read [Price et al., Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC2965790/),
[the supplement](https://doi.org/10.1021/ja106896t.s001) and
[2KCF](https://www.rcsb.org/structure/2KCF). Record your own answers
before opening the [lesson](../../docs/cookbook/16_pin_ww.md), the
[program](pin_ww.py) or the [expected results](test_pin_ww.py).

1. Which fields in supporting Table S1 distinguish Pin WW from 30g?
   Record the two termini, the first label and the change at label 30.
2. Identify the measured column in Table 2. What process, sign, temperature,
   solution and meaning of ± does the source support? Where does the
   experimental section differ from Figure S42?
3. Compare the printed difference with the difference of the printed
   values. Explain how to detect a reversed sign without treating a
   standard error as rounding tolerance.
4. Which group in 2KCF corresponds to the labeled asparagine? Identify
   another position where the experimental and deposited letters disagree.
   Does either observation support attributing the ΔΔG to a substitution?

## Evidence and interpretation

[Price et al. (2010)](https://doi.org/10.1021/ja106896t) report two
synthetic forms with a common 34-residue sequence, free amino and
carboxyl termini, and study labels 6–39. Supporting Table S1 identifies
the single N-linked GlcNAc on Asn30 in 30g. Figures S1 and S15 identify
the two mass spectra. The table provides the site assignment. An
intact mass alone would not distinguish modification at Asn26 from Asn30.

The measured column uses a two-state fit to variable-temperature CD at
55 °C (328.15 K). The general methods and supplement page S34 describe
10 mM sodium phosphate for solution preparation. Table 1 and Figure S42
give 20 mM for the CD measurements at pH 7. We use the pair-specific
Figure S42 label. The difference between the preparation and measurement
descriptions is unresolved. Keep the label specific to this study.
The predictions in Table 2 use a different temperature convention and
are excluded.

| Table 2 entry | Reported quantity | Printed ± term |
| --- | ---: | ---: |
| Pin WW | −0.25 kcal/mol | 0.04 kcal/mol |
| 30g | −0.36 kcal/mol | 0.05 kcal/mol |
| 30g minus Pin WW | −0.12 kcal/mol | 0.07 kcal/mol |

The final sentence of Table 2 note b describes the uncertainties as
standard errors. It follows the description of the prediction column,
which carries no ± values in the archived table. We apply the statement
to the printed experimental uncertainties. Figure S42 also reports
parameter standard errors for three runs per form. The source does not
supply the covariance needed to reconstruct the error of this difference
from the two printed errors. Retain its reported standard error. Do not
infer a confidence interval.

The subtraction of the displayed ΔG values gives −0.11 kcal/mol.
With rounding to the nearest hundredth, each printed number can
contribute up to 0.005 kcal/mol to a discrepancy. The observed
0.01 kcal/mol is compatible with that allowance. Reversing the sign
would give a discrepancy of 0.23 kcal/mol. The test is a consistency
check, independent of the reported errors. The unit conversion gives
−0.50208 kJ/mol with an error magnitude of 0.29288 kJ/mol. Those extra
digits are used only to verify conversion.

## Structural correspondence

The [unaltered NMR archive](2kcf.pdb.gz) contains 20 models. In chain A,
DBREF maps PDB residue IDs 3–36 to Pin1 positions 6–39. SEQADV identifies
two N-terminal tag residues. The experiment and structure have distinct
form IDs. MolSysMT computes correspondence on the full chain.

| Study label | Sequence index | PDB residue | MolSysMT group index | Result |
| --- | ---: | --- | ---: | --- |
| Asn30 | 24 | ASN 27 | 26 | Identical letter |
| Phe34 | 28 | TRP 31 | 30 | Different letter |

The printed chemical difference is visible through `form_value` and
`form_relation`. The two measured sequences are identical. There is
no substitution position or substitution-specific value. The Trp/Phe
mismatch concerns the deposited structure alone. Two selected NMR
models, a repeated model and a repeated selection yield one record
in `FoldingReview.folding_ddg`. No residue inherits the energy from a
free-text chemical description.

## Provenance and repetition

The [article XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC2965790.1/PMC2965790.1.xml)
and [supporting PDF](https://ndownloader.figshare.com/files/4393468)
were inspected separately on 28 December 2026. Only the structural data
are included, under the [wwPDB CC0 dedication](https://www.rcsb.org/pages/usage-policy).
The archive is a checkout fixture and stays outside the wheel.

| Input | Bytes | SHA-256 |
| --- | ---: | --- |
| PMC2965790.1 XML | 147,332 | `497d3fd601cee8f531e71dd792c2a5e95095f78a97bf2fa30f0dc5f1bdac0214` |
| Supporting information, file 4393468 | 33,871,002 | `f58914436b7de9d932071a9f08905a95e2bdff0bf92327813c7ce8e7fd19056f` |
| [2KCF revision 3](https://files.rcsb.org/download/2KCF.pdb.gz) | 192,340 | `6cc5f68bf5094648e73e42083bdf22cdd8a8bf4be2c3528eb4b720d1e7b47bbe` |

Use the [molecular environment](../../docs/cookbook/README.md#setup)
with the [pinned owner inputs](family_profile.md#family-and-structure-controls).
Run from the repository root.

```bash
python -m devguide.evidence.pin_ww
python -m pytest --receptor=llm tests/test_folding_forms.py devguide/evidence/test_pin_ww.py devguide/evidence/test_tc10b_ddg.py
```

**Separate input check.** The native PDB reader could not load the
[1I6C archive](https://files.rcsb.org/download/1I6C.pdb.gz) with blank
cell fields in CRYST1. [MolSysMT #818](https://git.uibcdf.org/MolI/molsysmt/issues/818)
records the input digest, both tested revisions and the reproduction.
The 2KCF example needs no parsing or editing in ProteinMT. Revisit 1I6C
with the owner's reader when support for this case is confirmed.
