# A reported folding ΔΔG for a single substitution in WW

**29 December 2026 · B2, V1, V3 and M1.** This control checks one
published equilibrium contrast. It reuses the [2KCF input](pin_ww.md#provenance-and-repetition)
from a different study. Independent scientific review remains open.

## Questions for independent review

Read [Price et al. (2011), Tables 1 and 2 and Equation 1](https://doi.org/10.1073/pnas.1105880108),
[Tables F and G of US8906681B2](https://patents.google.com/patent/US8906681B2/en)
and [2KCF](https://www.rcsb.org/structure/2KCF). Write down the initial
answers before inspecting the [lesson](../../docs/cookbook/17_ww_substitution.md),
[program](ww_substitution.py) or [tests](test_ww_substitution.py).

1. Identify the two nonglycosylated forms 5 and 5-F. Which original
   label is absent from both? Does the last label in Table F agree
   with the range in the preceding paragraph? Check the expected ions.
2. Which column in Table 1 concerns a different chemical contrast?
   Derive the appropriate difference from the two individual folding
   energies. Which coefficient in Table 2 measures the same contrast?
3. Specify the temperature, solution, order, units and meaning of ±.
   What evidence would be needed to reconstruct the uncertainty from
   the individual errors?
4. Locate the position on the original group axis of 2KCF. Record the
   status of the two following positions and the number of independent
   energy reports represented by the selected models.

## Construct identity

[Table 1 of the paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC3161607/)
lists loop sequences using the source labels 15–21. Both constructs
omit label 17. They share Ala18, nonglycosylated Asn19 and Arg21.
Only label 16 changes, from Ser to Phe. The authors describe synthetic
C-terminal acids and report checking identity by mass spectrometry.
The chemical descriptions refer to the study's declared forms.

[Table F](https://patents.google.com/patent/US8906681B2/en) gives the
complete sequences in entries 187 and 189. The introductory prose ends
the range at 38. The table header, the terminal glycine in both rows and
the expected monoisotopic masses in Table G support including 39. The
33 letters span labels 6–39 with one shared gap. The expected singly
protonated masses are 3837.9 and 3897.9 Da. Table G lists experimental
peaks at 3837.4 and 3898.1, respectively. The checks target the theoretical
column at its stated precision. The two documents concern the same
constructs and provide no independent experimental replication.

The checkout uses [Biopython's sequence mass calculation](https://biopython.org/docs/latest/api/Bio.SeqUtils.html#Bio.SeqUtils.molecular_weight)
with the protein monoisotopic table, and PyUnitWizard with Pint for
the proton mass and explicit conversion to daltons. Both full sequences
match the expected ions. Omitting the last letter fails both checks.
Mass alone cannot resolve order or localize a change. MolSysMT's
standard atomic mass calculation on a loaded structure addresses a
different question. No sequence mass method was added to ProteinMT.

## Which energy and which error?

The experiment used variable-temperature circular dichroism. Table 1
reports results at 65 °C for 10 µM protein in 20 mM sodium phosphate,
pH 7. Its ΔΔG column compares each glycosylated form with its nonglycosylated
counterpart. Using that column for this substitution would compare
different chemical states.

| Source | Quantity | Value in kcal/mol | Standard error in kcal/mol |
| --- | --- | ---: | ---: |
| Table 1, 5 | Folding ΔG | −0.38 | 0.02 |
| Table 1, 5-F | Folding ΔG | −0.02 | 0.03 |
| Table 2, type I β-bulge | Fitted C_F | +0.36 | 0.06 |

In Equation 1 the indicator for Phe16 changes from zero to one.
Both the glycosylation and Thr21 indicators stay zero. This leaves
only C_F in the fitted difference. The Table 2 coefficient is a
contrast fitted to the experimental data. It is recorded as a
measurement with a regression standard error. The two printed
Table 1 central values give the same 5-F minus 5 difference.
Their subtraction is an arithmetic check on the sign and column.
It supplies no second record. Neither a new regression nor an
assumption of independent errors is needed.

Conversion gives +1.50624 kJ/mol with a standard error of 0.25104
kJ/mol. The extra digits test conversion. The worked example displays
+1.51 ± 0.25 kJ/mol. Inspect the sign at the stated conditions only.
This comparison supplies no folding rates, kinetic barrier or method
accuracy.

## Which position survives the mapping?

MolSysMT maps each complete chain against the complete experimental
reference. Labels refer to distinct sequences. The structure has an
N-terminal tag, a longer loop and additional sequence differences.
The laboratory forms keep their own background and chemical state.

| Axis | Position |
| --- | --- |
| Published label | Ser16 |
| Experimental sequence, zero-based | 10 |
| 2KCF chain A, deposited ID | SER 13 |
| Original MolSysMT group index | 12 |

The two following experimental indices 11 and 12 lack unique partners.
Original group 13 is unpaired. Group 16 matches index 13 but has no
reported contrast. Group 30 has a structural sequence mismatch. These
three outcomes are distinct in the [public lookup](../../docs/api.md#energy-records-at-one-position).

The selected site has assignments C and E in structures 0 and 1.
The same record is visible from either region. Repeating a structure
or group does not replicate a source observation. The 2KCF structure
provides context for the matched residue. It cannot verify the
preparation or conformation of either experimental sample.

## Reproduction

Use the [molecular setup](../../docs/cookbook/README.md#setup) and the
[pinned owner inputs](family_profile.md#family-and-structure-controls).
The structural input is the unmodified local 2KCF archive, revision 3,
SHA-256 `6cc5f68bf5094648e73e42083bdf22cdd8a8bf4be2c3528eb4b720d1e7b47bbe`.
The cited tables were inspected on 29 December 2026. The checkout
reads only the transcribed facts and verified local coordinates.

```bash
python -m devguide.evidence.ww_substitution
python -m pytest --receptor=llm tests/test_folding_forms.py devguide/evidence/test_ww_substitution.py devguide/evidence/test_tc10b_ddg.py devguide/evidence/test_pin_ww.py
```
