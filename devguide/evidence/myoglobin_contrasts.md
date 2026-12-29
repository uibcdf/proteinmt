# Two myoglobin studies at the same residue

**29 December 2026 · M1, F1, B1, B2, V1 and V3.** This is a retrospective
check of published records. [Lesson 23](../../docs/cookbook/23_myoglobin_contrasts.md)
uses one loaded structure and two experimental references. Its strongest
assignment depends on a stated assumption about the thermal samples.

## Before reading the results

Give a second reader [1MBO](https://www.rcsb.org/structure/1MBO), the
[Stockholm excerpt](PF00042.29-myoglobin.sto), [Uzawa et al., Figure 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC2544544/)
and [Pinker et al., Table 1 and Figure 2](https://doi.org/10.1002/pro.5560020704).
Withhold the fixture and lesson answers. Ask the reader to do three things.

1. Identify both contrasts in the figure, recover the sign convention
   from the table notes and identify any row-specific uncertainty.
2. Place each label on the crystal and family reference. Which numbering
   and chemical facts are established for each preparation?
3. Introduce the [synthetic gene structure](https://pubmed.ncbi.nlm.nih.gov/2199973/)
   and the [pMb413 description](https://pmc.ncbi.nlm.nih.gov/articles/PMC3460423/).
   Record which assignments they support, which still require an assumption
   and which survive its withdrawal. Flag any difference between the
   thermal study's conservation denominator and the supplied alignment.

Record disagreements before opening the [checks](test_myoglobin_contrasts.py).
Independent scientific review remains open.

## What was transcribed

The selection rule is the two non-WT traces illustrated in
[Pinker et al. (1993), Figure 2](https://onlinelibrary.wiley.com/doi/pdfdirect/10.1002/pro.5560020704#page=2).
Read the numerical entries from [Table 1](https://onlinelibrary.wiley.com/doi/pdfdirect/10.1002/pro.5560020704#page=3).
The WT midpoint is 82.2 °C. The assay used heme with a cyanide ligand at
pH 9.6. The reported energy estimates come from a two-state interpretation
of thermal measurements. The [input records](myoglobin_contrasts.py)
keep the exact printed values and units.

| Figure label | Midpoint (°C) | Difference from WT (°C) | Reported ΔΔG (kcal/mol) | Conditional folding ΔΔG (kJ/mol) |
| --- | ---: | ---: | ---: | ---: |
| V66A | 83.6 | +1.4 | −0.75 | −3.138 |
| L149A | 79.0 | −3.2 | +1.60 | +6.6944 |

Note d takes the alternate midpoint minus WT. Note e includes a minus
sign and uses the WT midpoint. We therefore interpret the paper's
unfolding difference as WT minus alternate. Reversing both process and
order preserves the sign for ProteinMT's folding convention. This
operand order is an interpretation of the equation. PyUnitWizard
converts the published energies. The extra digits carry no additional
experimental precision. We assign no row-level error from other
quantities in the paper. The paper's alanine statistic concerns 62
mammalian myoglobins and a different question from the reference-letter
count below.

## Which sequence is known?

- [1MBO A](https://doi.org/10.2210/pdb1MBO/pdb) supplies 153 deposited
  residues in the oxygen-bound structure. The [apo study](apomyoglobin_review.md)
  uses these positions as a numbering reference. The sample lacks heme.
  Its weak class W at V66 refers to early amide protection.
- The thermal paper identifies a pMb413 source. The default
  `thermal_records()` leaves the full sample sequences and processing
  unknown. The two raw reports remain available with `unknown_sequence`
  and `unknown_processing`. Both normalized views are withheld.
- [Phillips et al. (1990)](https://pubmed.ncbi.nlm.nih.gov/2199973/)
  report a retained initiator Met and Asn at mature position 122.
  The [pMb413 report](https://pmc.ncbi.nlm.nih.gov/articles/PMC3460423/)
  describes the same features for that lineage. These sources do not
  verify terminal processing in Pinker's particular preparations.
  `thermal_records(assume_construct=True)` uses three **conditional**
  numbering sequences including Met0 and Asn122, with separate form
  identifiers. Only the two illustrated pairs are represented. Each
  source row is read twice and counted once.

## Expected placements and failure cases

Reuse the verified [1MBO input](apomyoglobin.py) and
[PF00042.29 panel](myoglobin_family.md#inputs-and-provenance). All
positions and columns below use zero-based indices except the PDB label.
The Cα serials are independent landmarks in the deposited file.

| PDB label | Cα serial | Group | Apo position | Conditional thermal position | Original family column | Thermal family column |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Val66 | 534 | 65 | 65 | 66 | 276 | 276 |
| Asp122 | 977 | 121 | 121 | 122, different letter | 594 | excluded |
| Leu149 | 1191 | 148 | 148 | 149 | outside | outside |

The full Pfam row covers PDB labels 26–142. Its exact placement fails
on the assumed recombinant reference even after the one-residue shift.
For that reference alone, keep original columns `[0, 594)` of every
row. The ungapped reference then matches `[26, 122)`. This is a
deliberate loss of coverage through the end of the segment. It preserves
the original column numbers and every accession at Val66. There are
22 valines among 124 resolved samples and one unresolved letter.
Leu149 already lies outside the original panel.

MolSysMT maps the extra Met to a gap and Asp122 to a substitution.
`for_group(121)` cannot return an identical thermal match. Each thermal
pair retains its own row and reports `different_forms` for the other.
Mixing the apo observations into the thermal review raises `ValueError`.
The structure provides context for both reviews. Neither the frequency
nor the protection class explains a ΔΔG, identifies a folding nucleus
or validates a predictor.

## Reproduction

Use the [molecular checkout](../../docs/cookbook/README.md#setup) with
the [tested providers](../optional_engine_review.md). The exercises run
from the pinned files and the two transcribed rows.

```bash
python -m pytest --receptor=llm devguide/evidence/test_myoglobin_contrasts.py \
    'devguide/evidence/test_checkout_lessons.py::test_checkout_lesson[23_myoglobin_contrasts.md]'
```
