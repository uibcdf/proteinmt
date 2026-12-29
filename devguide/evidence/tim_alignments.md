# Domain scope and alignment sensitivity on 1TCD

**28 December 2026 · F2 and F3.** [Lesson 8](../../docs/cookbook/08_domains.md)
and the [checkout study](tim_alignments.py) use the same inputs as
[lesson 7](tim_family.md#source-and-scope). This is a local control
for [ProteinMT #1](https://git.uibcdf.org/MolI/proteinmt/issues/1).

## Questions for a second reader

Use the two Stockholm files, the deposited labels and the supplied
intervals to record expectations before running the lesson.

1. Does finding the same four letters twice prove that there are two
   reported domains? What would change if the entire source were available?
2. Label 9 belongs to both copies. Which zero-based position does it
   occupy on copy B and on the Pfam row? What is the denominator for
   each coverage statement?
3. At fixed sample identity, can a change of column number preserve
   the contributing positions? Can equal counts hide a different
   contributing position? Which result changes if coverage must be 100%?

## One reported interval

The [domain tests](test_domain_architecture.py) use an artificial repeat
with known positions. A separate source fragment has two incompatible
maps. An alignment budget of one leaves a single witness and an
unfinished search. Three repeats give three optima and only two conflict
witnesses. No case supports assigning that fragment to a particular copy.
Two intervals supplied on the complete source resolve independently.
An overlapping third interval covers the remaining positions. No
individual match spans the entire form.

For 1TCD, MolSysMT supplies the represented sequence of B and the
[regional map](https://git.uibcdf.org/MolI/molsysmt/src/commit/5a481668ffbcc8449a484d61b3b6359f0b124f5a/molsysmt/topology/assess_sequence_alignment_region.py#L85).
The subject starts at deposited label 3. The Pfam row starts at 7
and ends at 250. The [deposit check](tim_family.md#compare-the-maps-to-the-deposit)
therefore predicts subject positions 4 through 247. All 244 pairs
agreed. That covers the entire supplied interval and 244 of the
249 positions on B. Groups 5 and 254 refer to position 6 on B.
Group 248 maps to position 0, outside the interval.

The supplied row gives the interval on its own sequence. Its completeness
as a biological domain remains unspecified. An agreed substitution, gap
or unresolved letter contributes no exact coverage. These conservative
rules describe correspondence. Inferring a domain boundary or assigning
family membership requires separate evidence.

## Two multiple alignments

The [Pfam excerpt](PF00121.26-panel.sto) is the first input. The second
is a [local FAMSA alignment](tim-famsa.sto) of the same eight ungapped
rows. Both retain the same occurrence and sample IDs. The checks verify
the entire ungapped sequence of every row before comparing position
statistics. Each sample has one vote throughout.

**Preparation record.** Linux x86-64, Python 3.14.10. This one-time
preparation used [PyFAMSA 0.7.0](https://pypi.org/project/pyfamsa/0.7.0/)
in an isolated temporary directory. The library exposes the
[FAMSA method](https://doi.org/10.1038/srep33964).
The [scoring-matrices package](https://pypi.org/project/scoring-matrices/)
supplied version 0.3.5. The wheels were checked against their PyPI
digests. Only the resulting alignment belongs to the study inputs.

| Input or result | SHA-256 |
| --- | --- |
| PyFAMSA 0.7.0 CPython abi3 Linux x86-64 wheel | `16b65d55d32efb46034973cba9c22b1567648fa7a1094ebfff569065dac06912` |
| scoring-matrices 0.3.5 CPython abi3 Linux x86-64 wheel | `32d723895fda58e61539e67a4028ee04896cacdda12bcb493389af60b073ed85` |
| FAMSA Stockholm file, 2,429 bytes | `6af116531a37bbdc221d0cbd4e7639c7038360ebc01e87a14f8e42ee373ec55c` |

1. Use `panel_rows()` in Pfam file order. Remove gaps after the recorded
   case normalization. Supply each occurrence ID and sequence as ASCII
   bytes to `pyfamsa.Sequence`. Keep the source sample ID separately.
2. Run `Aligner(threads=1, guide_tree="upgma", keep_duplicates=True).align`
   on the eight records. Other settings were the library defaults,
   including PFASUM43 and automatic refinement. Check the returned IDs
   and compare the ungapped letters against every input.
3. Restore source order by occurrence ID. Write the aligned strings
   with Biopython 1.88 `AlignIO.write` in Stockholm format, with each
   record's ID, empty description and `accession` annotation set to the
   sample ID. Read the file back and verify all identities again.

Two runs with network and model imports blocked produced identical
bytes. The lesson reads the archived result without loading either
preparation package. There is no ProteinMT alignment engine dependency.

| Required observations | Minimum coverage | Unchanged | Changed | Incomparable |
| --- | --- | --- | --- | --- |
| 2 | 75% | 233 | 4 | 7 |
| 8 | 100% | 233 | 0 | 11 |

The 1,423 Pfam columns and 248 FAMSA columns share 244 ungapped
reference positions. At position 2, columns 88 and 2 have the same
contributors. At position 30 the Arabidopsis and yeast rows move
relative to the reference. Coverage rises from 7/8 to 8/8. Requiring
all eight observations withholds the comparison. The change of
threshold provides no evidence of agreement.

## Equal counts with a different source position

In a separate exercise, hold each of seven pairs fixed. Retain the Pfam
columns of the reference and one companion. Compare against each optimum
from MolSysMT's [pairwise alignment](https://git.uibcdf.org/MolI/molsysmt/src/commit/5a481668ffbcc8449a484d61b3b6359f0b124f5a/molsysmt/topology/get_sequence_alignment.py#L19)
with BLOSUM62 and its default terminal policy. Require both observations.
Limit each pair to four alignments and stop if the optimum count is
unavailable or larger. The seven pairs yield 16 comparisons in all.

With `TPIS_DROME/5-246`, both optima give the same letter counts as
Pfam at reference position 49. The companion contributes position 48
instead of 49 within its own ungapped row. These indices start at zero
within the fragment. The [checks](test_tim_alignments.py) distinguish
this change from a shift in column number. Each comparison concerns
two rows only. No optimum is treated as an independent sample.

## Reproduction and limits

Use the [tested MolSysMT and Biopython environment](family_profile.md#family-and-structure-controls)
from the checkout. The [installed checks](../../tests/test_family_intervals.py)
cover input identity, empty evidence and recovery of source positions.

```bash
python -m pytest --receptor=llm tests/test_family_intervals.py devguide/evidence/test_domain_architecture.py devguide/evidence/test_tim_alignments.py
```

The two alignments reuse one small convenience sample. The comparison
does not identify a preferred alignment, verify orthology or measure an
evolutionary rate. Independent domain labels, boundary uncertainty on
real repeats and a second-reader review remain open.

**Follow-up · 28 December 2026.** The [doublecortin study](dcx_domains.md)
compares two published sets of domain intervals on a real partial
construct. Neither set is a definitive physical boundary.
