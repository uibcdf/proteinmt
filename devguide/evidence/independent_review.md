# Independent review sheet

Use the original inputs and record an answer for each question before
opening a worked example. A reviewer who has seen one answer should
mark that case as previously seen. Save this sheet outside the checkout.
Keep the first pass even if a later check changes the conclusion.

## Reviewer record

| Field | Entry |
| --- | --- |
| Reviewer and area of expertise | |
| Date, elapsed time and previous exposure to the cases | |
| Software versions and input hashes | |
| First pass saved at and SHA-256 | |
| Help needed, unclear terminology or failed steps | |

## Structure

Use [1TCD](https://www.rcsb.org/structure/1TCD), the original PDB text
and the corresponding H5MSM file. Check the chains, missing residues
and residue labels before asking MolSysMT for group indices. Examine
labels 7 and 9 in each copy and the first resolved residue of each chain.
Which groups correspond? Which apparent shifts follow from the deposit?
What changes if the display contains only one copy?

Record the evidence for each match and every unresolved position.

| Copy | Deposited label | Group index | Evidence or reason for abstaining |
| --- | --- | --- | --- |
| A | | | |
| B | | | |

## Family

Read the eight supplied rows of PF00121 from Pfam 26. Use
`TPIS_TRYCR/7-250` as the reference. Count columns from zero, including
insertions. Find the column corresponding to label 9 in each copy.
Count independent samples, observed letters and the frequency of the
reference letter. Repeat with P60174.4 and P17751.5 sharing a single
vote. What happens to the denominator when both copies are displayed?
Locate one populated column with no reference position.

| Reference position and column | Observed and total samples | Frequency | Effect of alternate weights |
| --- | --- | --- | --- |
| | | | |

## Folding

Use [Uzawa et al., Figure 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC2544544/)
and [1MBO](https://www.rcsb.org/structure/1MBO). For each panel, record
the reported probe and the times measured. Find the corresponding
residue and check the availability of the named atom. Which claims
survive the change in preparation between experiment and coordinates?
What can you infer about the ordering of folding events?

| Panel | Source label and time evidence | Group and atom evidence | Supported conclusion and limits |
| --- | --- | --- | --- |
| A | | | |
| B | | | |
| C | | | |

## After the first pass

Ask the coordinator for the worked examples. Record agreement at the
level of each claim, with a source or a reproducible check for each
discrepancy. Attach the first pass and the completed comparison.

| Case | Agreement, disagreement or unresolved | Explanation and proposed change |
| --- | --- | --- |
| Structure | | |
| Family | | |
| Folding | | |
