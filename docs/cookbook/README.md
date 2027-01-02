# Working with ProteinMT

Start from the question closest to your research. Within each lesson,
run the Python cells in order in a fresh notebook. Make a prediction
before reading the checks. The shell commands reproduce the complete
studies from the repository root. See the [API reference](../api.md)
when substituting your own inputs.

| Lesson | You will learn to distinguish | Evidence |
| --- | --- | --- |
| [1. Regions in context](01_regions.md) | Selection, full extent, missing connectivity and differences between copies | 181L, a capped model and 1TCD |
| [2. Models and contacts](02_models.md) | Residue labels, regional boundaries, exposure and contact recurrence | Trp-Cage NMR models and a villin HP35 trajectory |
| [3. Family support](03_family.md) | Occurrences, distinct sample IDs, strata, coverage and reference frequency | Synthetic panels with a structural extension |
| [4. Forms and measurements](04_forms.md) | Matched readings, missing measurements, a saved forecast and a ΔΔG bound | Synthetic controls |
| [5. Folding experiments](05_folding.md) | Native exchange, early protection, a kinetic Φ and a separate energy report | TC5b, apomyoglobin, TC10b and a synthetic two-copy control |
| [6. Review after a correction](06_evidence.md) | Input identity, map revisions, archived values and product scope | Saved function scores, assay metadata, synthetic readings and a PeptideMT record |
| [7. A family on two copies](07_tim_family.md) | Deposited labels, alignment gaps, separate environments and shared sample counts | Eight Pfam TIM rows and both copies of 1TCD |
| [8. Domain intervals and alignment changes](08_domains.md) | Conflicting maps, partial support and changed contributors at fixed sampling | A synthetic repeat, 1TCD and two alignments of the same eight rows |
| [9. A partial doublecortin construct](09_doublecortin.md) | Source boundaries, the deposited sequence and represented groups in each copy | Human doublecortin, 5IP4 chains D and E, UniProt and Pfam |
| [10. Functional claims on a fragment](10_function.md) | Source evidence, explicit contradiction, missing metadata and coverage on two copies | Illustrative claims on the 5IP4 inputs |
| [11. Scores on one sequence](11_position_profile.md) | A reported zero, an unscored input, an excluded position and a gap in a molecular copy | A synthetic repeat and a teaching profile on 5IP4 |
| [12. Compare two measurements](12_properties.md) | Compatible conditions, a signed difference, a one-sided limit and a combined uncertainty | Synthetic readings with different units |
| [13. Compare disorder predictions](13_disorder.md) | Exact sequence identity, masked residues, shared coverage, ranking and binary calls | Two archived CAID3 submissions against Disorder-PDB |
| [14. Verify the input to a sequence predictor](14_installed_disorder.md) | Deposited and represented residues, changes during FASTA parsing and local reproducibility | Doublecortin in 5IP4 and a separate installed metapredict control |
| [15. Does the alignment cover the measurement?](15_myoglobin.md) | An uncovered residue, a sparsely sampled column and an observed reference letter | Apomyoglobin NMR measurements, 1MBO and 125 aligned myoglobins |
| [16. One sequence, two chemical forms](16_pin_ww.md) | A whole-form ΔΔG, a standard error, rounding and the scope of a residue assignment | Pin WW and 30g, with the 2KCF NMR ensemble |
| [17. A single substitution on two models](17_ww_substitution.md) | A measured contrast, its fitted error and ambiguous neighbors | Nonglycosylated WW forms 5 and 5-F on 2KCF |
| [18. How much does the reference matter?](18_ddg_benchmark.md) | A prediction error, paired coverage, a zero-change baseline and uncertainty across entries | Archived DDGun and DDGun3D values on S669 and S461 |
| [19. Where did the difference occur?](19_proteoforms.md) | A deletion, an ambiguous repeat, an incomplete comparison and a chemical difference | Artificial forms and both WW studies from lessons 16 and 17 |
| [20. Which requirements can we assess?](20_design_review.md) | The permitted region, an observed change, a saved forecast and a separate retention check | Two synthetic proposals and successive disclosures |
| [21. Which folding measurement belongs to this pair?](21_proteoform_ddg.md) | Whole-form and single-substitution measurements, uncertainty definitions and a structural reference | Both WW studies, two models of 2KCF and a TC10b control |
| [22. One measurement, one family column and two copies](22_folding_context.md) | Alignment coverage, sampling, correspondence in each copy and experimental replication | A synthetic two-copy system, the myoglobin family on 1MBO and WW forms on 2KCF |
| [23. What do two myoglobin studies share at Val66?](23_myoglobin_contrasts.md) | Follow one residue through two numbering systems, a family mismatch and two thermal contrasts | 1MBO, 125 aligned myoglobins, apo protection and the two curves compared with WT by Pinker et al. |
| [24. Which regions have experimental folding evidence?](24_folding_regions.md) | Inspect every selected region and trace a record across models and copies | 1MBO, TC5b in 1L2Y and a synthetic interval |
| [25. How much of a folding region was examined?](25_regional_coverage.md) | Compare structural extent, family counts and experimental resolution | Val66 on 1MBO, a fragment without sample IDs and two synthetic copies |
| [26. Do folding Φ measurements track family conservation?](26_phi_conservation.md) | Check kinetic attribution, sampling and exposure across a reported series | TC10b, 2JOF, human Pin1 WW, 20 models of 2KCF and a local alignment |
| [27. Does the exposure control change the comparison?](27_relative_exposure.md) | Compare relative exposure and repeat the analysis on another domain | Pin1 WW and CAfn2 |
| [28. Which proteins can be evaluated with the direct V3 input?](28_disorder_panel.md) | Check the input alphabet and reference masks | CAID3 and a synthetic control |
| [29. Can the published DDGun error be reproduced?](29_stability_sources.md) | Compare two sources and inspect shared coverage | S669 and S461 |
| [30. Which requirements can a historical enzyme study answer?](30_enzyme_review.md) | Check a reported midpoint and activity against a teaching brief | Yeast TIM and 1YPI |
| [31. When does a peptide observation support a product requirement?](31_peptide_product.md) | Revisit placements and the whole-product reading under a new brief | Synthetic PeptideMT snapshot and reagent |
| [32. What did a folding review actually establish?](32_folding_record.md) | Reopen an operation and inspect the missing protons | Recorda, 1MBO and three apo profiles |
| [33. How much does shared family annotation change the comparison?](33_family_archives.md) | Separate annotation coverage from weighting | CAID3, S461 and two Pfam crosswalks |
| [34. Which evidence tests an early folding prediction?](34_early_archive.md) | Distinguish early labels from native protection | Benchmark30 and two archived score sets |
| [35. Which claims survive a changed map or a missing product reading?](35_component_reviews.md) | Trace saved proposals and specimen identity | ModelMT example, 1TCD and PeptideMT literature review |
| [36. Do the differences in a historical enzyme table agree?](36_enzyme_table.md) | Separate absent measurements from a printed zero | Sullivan et al., Table 1 |
| [37. Where was a processing event or modification reported?](37_feature_sites.md) | Source localization and sequence ambiguity | Synthetic precursor and mature form |
| [38. Which variant differences were observed?](38_variant_effects.md) | Paired uncertainty, repeated forms and earlier forecasts | Synthetic reading panel |
| [39. What evidence belongs to one residue in a helix?](39_folding_group.md) | Individual observations and regional coverage | 1MBO, Pfam, early protection and two conditional thermal contrasts |
| [40. Which positions support the comparison?](40_common_positions.md) | Common coverage, tied scores and conditioning | A masked profile and Benchmark30 |
| [41. Do two methods cover the same measurements?](41_paired_errors.md) | Bias, absolute error and a baseline on identical rows | Invented ΔΔG reports with a missing estimate |
| [42. Where was the modification reported?](42_ww_specimens.md) | Whole-form energy, localization and structural context | Pin WW, 26g, 30g, a family alignment and 2KCF |
| [43. Which position carries the predicted error?](43_model_axes.md) | Model axes, molecular copies and directional errors | ModelMT, P52270 and 1TCD |
| [44. Can one ion identify which copy gave the signal?](44_fluorescence.md) | One peptide result, two placements and a whole-product measurement | PeptideMT, tdTomato and two experimental studies |
| [45. Prepare an independent reading](45_reader_packet.md) | Input verification and human agreement | Original 1TCD, Pfam and 1MBO inputs |
| [46. What changed when a label was withdrawn?](46_label_revision.md) | Separate changes to scores, coverage and class | Illustrative labels and two saved profiles |
| [47. How many distinct positions do two copies cover?](47_profile_copies.md) | Compare the full sequence, each copy and a clipped region | 5IP4 and a teaching profile |
| [48. Which part of a region was selected in each frame?](48_profile_frames.md) | Follow a moving selection through a repeated frame | Trp-Cage and a constant profile |
| [49. Does one family dominate the comparison?](49_family_panel.md) | Check shared annotations, equal weights and omissions | Five illustrative proteins |
| [50. Can a benchmark label be placed on a different specimen?](50_archive_context.md) | Interpret family coverage and a molecular match | S461 annotations, CAID3, Benchmark30 and 1MBO |
| [51. How much of the selection supports a helix?](51_structure_summary.md) | Count residues, separate labels from supported regions and inspect coverage | Two 181L inputs |
| [52. Did the residue change class or did the boundary move?](52_frame_changes.md) | Compare distinct structures within a chemical state | Trp-Cage and a moving selection |
| [53. Which residue does “3” identify?](53_deposit_numbers.md) | Match a deposited sequence and look up a number in a specific copy | 1TCD and 5IP4 |
| [54. Which coordinates have a source?](54_coordinate_history.md) | Audit a region and correct a hypothetical conflict | 1TCD |
| [55. How far does a protection measurement reach?](55_protection_context.md) | Trace an amide probe to a helix in a different specimen | 1MBO |
| [56. How exposed is this part of the protein?](56_protein_exposure.md) | Inspect measured area and apply a named scale to a subset | 181L |
| [57. Which models contributed to this exposure range?](57_model_exposure.md) | Compare a shared selection and a moving selection | Trp-Cage |
| [58. Does the comparison survive a coordinate provenance check?](58_copy_exposure.md) | Restrict paired areas to positions with explicit records | 1TCD |
| [59. Can several assay tables be compared?](59_property_series.md) | Identify eligible reports, name pairs and trace reuse | Synthetic solubility data |
| [60. Does this assay describe the protein in my structure?](60_property_context.md) | Keep whole-protein measurements with their actual specimens | Myoglobin |
| [61. Which observations belong to the same position?](61_protein_context.md) | Trace two copies to one family column and its sampling sensitivity | 1TCD |
| [62. How much of each domain is represented?](62_domain_context.md) | Compare annotation, construct, representation and selection | 5IP4 |
| [63. Which residues stay in the region when the selection moves?](63_moving_context.md) | Read complete runs across a changing selection | Trp-Cage |
| [64. Which positions carry experimental evidence?](64_assay_context.md) | Locate amide measurements on a partial alignment | Myoglobin |
| [65. Which claims reach the same position?](65_claim_coverage.md) | Trace a shared record and two overlapping domains | 5IP4 and illustrative claims |
| [66. How much of the claim has a saved score?](66_claim_profiles.md) | Check full and selected coverage against a saved profile | 5IP4 and illustrative scores |
| [67. Which positions survive a moving selection?](67_claim_frames.md) | Inspect labelled coverage by model and region | Trp-Cage and illustrative labels |

## Setup

For the core examples, use the [test environment](../../devtools/conda-envs/test_env.yaml).
For molecular work use the [development environment](../../devtools/conda-envs/development_env.yaml).
In an isolated environment with those dependencies, install the
checkout from its root.

```bash
python -m pip install --no-deps --no-build-isolation .
```

The core of lesson 3 runs with the Python standard library and ProteinMT.
Lessons 4 and 12 add PyUnitWizard. Lessons 1, 2, the structural extension of 3
and lessons 5, 7–10 use MolSysMT with MDTraj and Biopython. Exact molecular
results refer to the [tested MolSysMT source and native extension](../../devguide/evidence/family_profile.md#family-and-structure-controls).
Older builds may lack the grouped minimum-distance report. Check the
[provider review](../../devguide/optional_engine_review.md) when reproducing a study.

Lesson 11 starts with the core installation. Its [structural extension](11_position_profile.md#add-a-structure-later)
uses the same molecular setup as lesson 9. That extension and lessons
5–10 use local fixtures, so keep the repository root as
your working directory. The two optional extensions in lesson 6 need
the recorded [Praxis](../../devguide/evidence/README.md#repeat-the-offline-reader)
or [PeptideMT](../../devguide/evidence/form_review.md#reproduction)
inputs. No lesson downloads a model or starts a prediction service.

Lesson 13 uses the core installation and the checkout. Its optional full
replay reads two [local CAID3 files](../../devguide/evidence/caid_disorder.md#inputs).

Lesson 14 uses the molecular setup and checkout from lesson 9. Only the
explicit `--installed` command needs [metapredict and the CPU runtime](../../devguide/evidence/metapredict_check.md#environment).

Lesson 15 uses the same checkout and molecular setup as lessons 5 and 7.
Lessons 16 and 17 use that setup, PyUnitWizard and the local 2KCF file.
Lesson 18 uses PyUnitWizard and the checkout. The optional [recalculation](../../devguide/evidence/ddg_benchmark.md#reproduction)
needs Python 3.12 or later and two local CSV files.

Lessons 19 and 20 use MolSysMT with Biopython and the local form
records from the checkout. They need no coordinate files.
Lesson 21 uses the molecular setup, PyUnitWizard and the local 2KCF
file from lessons 16 and 17.
Lesson 22 uses the same setup plus the local myoglobin alignment
and 1MBO file from lesson 15.
Lesson 23 uses the same myoglobin files, molecular setup and PyUnitWizard.
It needs no external downloads. IPython is optional for inspecting the summaries.
Lesson 24 uses the myoglobin inputs from lesson 23 and the TC5b and
two-copy examples from lesson 5.

Lesson 25 uses the same setup as lesson 24.

Lesson 26 uses the same setup with the bundled 2JOF and 2KCF files
and the local WW alignment.

Lesson 27 uses the molecular setup and local domain alignments.
Lessons 28 and 29 use archived summaries. Their optional source
checks require the separate public inputs described in each lesson.

Lesson 30 uses the molecular setup and 1YPI. Lesson 31 uses the
PeptideMT and MolSysMT checkout from lesson 6.

Lesson 32 needs Recorda with `recorda.call`. Lesson 33 uses NetworkX.
Lesson 34 uses Biopython. Lesson 35 needs ModelMT and the PeptideMT
source checkout including its example and review sheet. See the
[input register](../../devguide/evidence/follow_up.md) for exact revisions.

Lesson 37 uses MolSysMT and Biopython. Lesson 38 uses the core package.
Lesson 39 uses the molecular setup and the offline myoglobin inputs.

Lesson 40 needs the core installation. Lesson 41 adds PyUnitWizard.
Lessons 42–45 use the molecular setup. Lessons 42 and 44 need PeptideMT.
For the optional original files in lessons 43 and 44 follow the
[combined study instructions](../../devguide/evidence/combined_studies.md).
The installed package does not include the research inputs.

Lesson 46 needs the core package. Lessons 47 and 48 use MolSysMT.
Lessons 49 and 50 use NetworkX through the `family` extra. For the
optional archive and molecular sections of lesson 50 use the
[profile study inputs](../../devguide/evidence/profile_support.md#run-the-controls).

Lessons 51–55 use the molecular setup and [verified local inputs](../../devguide/evidence/structural_evidence.md).
Lesson 53 needs MolSysMT with `topology.get_deposited_sequence`.

Lessons 56–58 and 60 use the molecular setup and the [biophysical study inputs](../../devguide/evidence/biophysical_review.md).
Lesson 59 uses the package and PyUnitWizard.

Lessons 61–64 use the molecular setup and the verified local inputs in
the [integrated study](../../devguide/evidence/protein_context.md).

Lessons 65–67 use the molecular setup and the [functional context controls](../../devguide/evidence/functional_context.md).

To check all 67 lessons in a prepared checkout, run the following
tests. Each lesson starts with a fresh namespace and shares variables
between its own cells. A separate check looks for direct calls to each
public function in the Python cells. The command register covers the
checkout studies, including exercises with local fixtures.

```bash
python -m pytest --receptor=llm tests/test_cookbook.py devguide/evidence/test_checkout_lessons.py
```

## Benchmark register

These are teaching and regression cases. The [benchmark specifications](../../devguide/scientific_benchmarks.md)
record the independent evaluations still needed for scientific claims.
Keep an independent answer key separate from the worked lessons.

| Question and benchmark | Reproduce or extend | Acceptance check |
| --- | --- | --- |
| C1 and M1, regions and axes | [1](01_regions.md), [2](02_models.md), [187L structure IDs](../../devguide/protein_characterization.md#trace-the-contributing-structures) | Preserve original groups, frame IDs and unresolved comparisons. |
| C1, M1 and B1, evidence in a region | [2](02_models.md#inspect-the-region-around-one-residue), [5](05_folding.md#locate-measurements-within-a-region), [controls](../../devguide/scientific_benchmarks.md#regional-evidence-on-one-copy) | Follow the actual boundaries in one frame. Only its selected identical pairs can place observations. |
| F1, alignment projection | [3](03_family.md), [pentalanine and viewer](../../devguide/evidence/family_profile.md#inspect-coverage-on-a-structure) | A display selection preserves the complete map and sample counts. |
| M1, F1 and F3, Pfam on 1TCD | [7](07_tim_family.md), [source and checks](../../devguide/evidence/tim_family.md) | Both copies recover the same source column. Changing the weights leaves the correspondence intact. |
| F2 and F3, repeats and realignment | [8](08_domains.md), [source and controls](../../devguide/evidence/tim_alignments.md) | Withhold a disputed placement and distinguish a column shift from a change of contributor. |
| F2 and M1, domain coverage by copy | [9](09_doublecortin.md), [source and controls](../../devguide/evidence/dcx_domains.md) | Separate an omitted domain segment from a chain gap. Repeat with different boundaries on the same sequence. |
| A1 and A2, scope of a supplied claim | [10](10_function.md), [interpretation controls](../../devguide/functional_annotation.md#review-a-supplied-claim) | Distinguish a negative record from an incompatible one and follow the same source interval onto two copies. |
| A2 and B1, single-sequence scores | [11](11_position_profile.md), [profile controls](../../devguide/scientific_benchmarks.md#single-sequence-profile) | Keep a zero on the correct occurrence of a repeated letter and preserve the score axis across copies. |
| A2 and B1, archived disorder predictions | [13](13_disorder.md), [CAID3 comparison](../../devguide/evidence/caid_disorder.md) | Explain why two different coverage failures remove the same positions and why 86 targets contribute only to pooled AUC. |
| A2, B1 and M1, local execution | [14](14_installed_disorder.md), [installed check](../../devguide/evidence/metapredict_check.md) | Match two full inputs and their score digests. Preserve a prediction across a gap and withhold a changed input. |
| F3, sampling and alignment | [3](03_family.md), [alignment revisions](../../devguide/scientific_benchmarks.md#f3-sampling-and-alignment) | Distinguish changed support from shifted column indices. |
| V1, V3 and B2, form and energy contrasts | [4](04_forms.md), [folded fractions](../../devguide/biophysical_properties.md#review-observed-folding-changes) | Retain unknowns, conditions, direction, units and bounds. |
| B1, native exchange | [5](05_folding.md#locate-a-specific-proton), [blind review](../../devguide/evidence/tc5b_review.md) | Match the proton and preserve the original measurement count. |
| B1, early protection | [5](05_folding.md#separate-the-pulse-from-the-refolding-time), [blind review](../../devguide/evidence/apomyoglobin_review.md) | Identify sampled delays and the difference between forms. |
| F1, M1 and B1, family interval and protection | [15](15_myoglobin.md), [source and controls](../../devguide/evidence/myoglobin_family.md) | Keep the three probes, distinguish a sparse column from an uncovered residue and recover the original counts. |
| B1, barrier evidence | [5](05_folding.md#read-a-reported-phi), [blind review](../../devguide/evidence/tc10b_review.md) | Distinguish zero, absence and missing preparation details. |
| B2, reported equilibrium energy | [5](05_folding.md#trace-a-reported-equilibrium-energy), [review questions](../../devguide/evidence/tc10b_review.md#equilibrium-review) | Preserve the sign, temperature, printed uncertainty and study identity on the same structure. |
| V1, V3 and B2, a change of chemical state | [16](16_pin_ww.md), [review questions](../../devguide/evidence/pin_ww.md#before-opening-the-results) | Recover the two forms and the uncertainty definition. Distinguish the site of the chemical modification from a substitution. |
| B2, V1, V3 and M1, a single substitution | [17](17_ww_substitution.md), [review questions](../../devguide/evidence/ww_substitution.md#questions-for-independent-review) | Check the coefficient against two printed energies. Recover its standard error and its unique placement. |
| B2 and V2, retrospective error | [18](18_ddg_benchmark.md), [study protocol](../../devguide/evidence/ddg_benchmark.md#comparison-protocol) | Separate coverage, sample composition and revised observations with predictions held fixed. Count inverse checks separately. |
| V1, complete forms | [19](19_proteoforms.md), [sequence controls](../../devguide/variants_and_proteoforms.md#compare-complete-sequences) | Reverse a deletion, preserve ambiguity in a repeat and recover the independently located change. |
| D1, supplied proposals | [20](20_design_review.md), [brief and readings](../../devguide/protein_design.md#reviewing-an-enzyme-brief) | Retrieve the out-of-region change and each observation independently. Keep earlier assessments intact. |
| V1, V3, B2 and M1, folding measurements by pair | [21](21_proteoform_ddg.md), [two WW pairs](../../devguide/scientific_benchmarks.md#two-ww-pairs-and-one-structure) | Match each energy and uncertainty to its pair. Withhold only the site assignment when the map is unavailable. |
| F1, F3, B1, B2 and M1, measurements in context | [22](22_folding_context.md), [independent axes](../../devguide/scientific_benchmarks.md#family-and-structure-at-a-measured-position) | Preserve the sample denominator and the original measurement across copies, limited selections and incomplete maps. |
| F1, B1, B2, V1, V3 and M1, two myoglobin studies | [23](23_myoglobin_contrasts.md), [sources and controls](../../devguide/evidence/myoglobin_contrasts.md) and [notebook review](../../devguide/notebook_review.md) | Keep the two experimental forms separate. Identify which site assignments require a construct assumption and which residue falls outside the alignment. |
| C1, M1, B1, B2 and F1, regional coverage | [24](24_folding_regions.md), [regional controls](../../devguide/scientific_benchmarks.md#folding-observations-across-regions) | Count aligned positions and observed amides independently. Follow one original record through each selected copy. |
| C1, M1, F1 and B1, coverage by resolution | [25](25_regional_coverage.md), [coverage controls](../../devguide/scientific_benchmarks.md#coverage-by-experimental-resolution) | Exclude one probe, withhold sample counts and recover the original observation at its reported resolution. |
| B1, F1, F3 and M1, kinetic observations and conservation | [26](26_phi_conservation.md), [study controls](../../devguide/evidence/ww_phi.md) | Reproduce the position counts, change the family weights and vary the exposure rule. |
| B1 and F3, relative exposure | [27](27_relative_exposure.md), [source controls](../../devguide/evidence/phi_exposure.md) | Check the effect of residue size and a separate experimental series. |
| A2, input coverage | [28](28_disorder_panel.md), [provider evidence](../../devguide/evidence/metapredict_check.md) | Preserve masked positions and distinguish the archived submission from the installed provider. |
| B2 and V2, archive consistency | [29](29_stability_sources.md), [source review](../../devguide/evidence/ddg_benchmark.md) | Match the direct rows and check the available and shared samples. |
| D1 and D4, historical review | [30](30_enzyme_review.md), [study notes](../../devguide/evidence/milestones.md#enzyme-records) | Distinguish a reported difference from a requirement with incomplete conditions. |
| D5, complete product | [31](31_peptide_product.md), [PeptideMT controls](../../devguide/evidence/test_reagent_example.py) | Keep two placements and one isolated result while withdrawing the product reading. |
| B1, operation record | [32](32_folding_record.md), [session checks](../../devguide/evidence/test_folding_recorda.py) | Reopen the parent and locate the actual alignment operation and incomplete atom placements. |
| A2 and B1, shared families | [33](33_family_archives.md), [crosswalks](../../devguide/evidence/follow_up.md#family-annotations) | Keep unknown labels and shared domains visible. Compare the same paired records under alternate weights. |
| B1, early folding | [34](34_early_archive.md), [source checks](../../devguide/evidence/follow_up.md#early-folding) | Reproduce the training population and the original binary labels before comparing ranks. |
| D5, receiving evidence | [35](35_component_reviews.md), [component checks](../../devguide/evidence/follow_up.md#component-reviews) | Preserve the failed attempt and unaffected map. Withhold the missing product result. |
| D1 and D4, source arithmetic | [36](36_enzyme_table.md), [source check](../../devguide/evidence/follow_up.md#historical-enzyme-table) | Preserve both reported and recomputed differences, including a discrepancy. |
| V1, site evidence | [37](37_feature_sites.md), [reciprocal controls](../../devguide/evidence/test_variant_context.py) | A resolved sequence pair cannot choose between experimental alternatives. |
| V3, supplied series | [38](38_variant_effects.md), [pairing checks](../../tests/test_variant_effects.py) | Separate a measured zero, unavailable contrast and disagreement with an earlier forecast. |
| B1, B2 and F1, one group | [39](39_folding_group.md), [placement checks](../../devguide/evidence/test_myoglobin_contrasts.py) | Three selected members of one helix share one observed group. A second study has a different reference. |
| A2 and B1, labelled positions | [40](40_common_positions.md), [archive](34_early_archive.md) | Compare the masks before interpreting the two statistics. |
| B2, matched occurrences | [41](41_paired_errors.md), [controls](../../tests/test_comparisons.py) | Keep the baseline on the same measurement axis, including repeated forms. |
| B2 and V1, reported features | [42](42_ww_specimens.md), [study](../../devguide/evidence/combined_studies.md#three-pin-ww-specimens) | A reported modification can have positional context without a measured substitution. |
| D3, structure | [43](43_model_axes.md), [originals](../../devguide/evidence/combined_studies.md#model-and-crystal) | Reverse the two confidence axes and check each value. |
| D5, whole product | [44](44_fluorescence.md), [source](../../devguide/evidence/combined_studies.md#tdtomato) | Withdraw the whole-product result while retaining one observed ion. |
| Independent review | [45](45_reader_packet.md), [preflight](../../devguide/evidence/review_packet.py) | Verify a new blank packet separately from the reader's findings. |
| E2, corrected labels | [46](46_label_revision.md), [checks](../../tests/test_profile_support.py) | Two withdrawn labels remove one paired position. |
| M1 and B1, profiles on copies | [47](47_profile_copies.md), [maps](../../devguide/evidence/test_profile_placement.py) | Five selected groups cover four original positions. |
| C1 and B1, ensembles | [48](48_profile_frames.md), [frames](../../devguide/evidence/test_structural_profiles.py) | Count each frame once and keep absences visible. |
| F3, sampling | [49](49_family_panel.md), [split controls](../../tests/test_profile_support.py) | An unscored protein connects two annotated targets. |
| B1 and F3, archived panels | [50](50_archive_context.md), [study](../../devguide/evidence/profile_support.md) | Inspect paired support by protein and family. Keep the structure and reference assay distinct. |
| C1, structural support | [51](51_structure_summary.md), [52](52_frame_changes.md) | Inspect the denominator, boundary evidence and missing selection per model. |
| M1, declarations and evidence | [53](53_deposit_numbers.md), [54](54_coordinate_history.md), [controls](../../devguide/evidence/test_coordinate_history.py) | Distinguish chain labels, missing declarations, gaps and conflicting sources. |
| M1 and B1, experimental scope | [55](55_protection_context.md), [interval controls](../../devguide/evidence/test_folding_review.py) | Keep the source resolution while inspecting a complete region. |
| B1 and C1, exposure | [56](56_protein_exposure.md), [57](57_model_exposure.md), [58](58_copy_exposure.md) | Compare the contributors to an area total, a relative mean and a difference between copies. |
| B1 and B2, whole-protein measurements | [59](59_property_series.md), [60](60_property_context.md), [controls](../../tests/test_properties.py) | Resolve measurement pairs and preserve unpaired sources and form differences. |
| M1, C1, F1, F2, F3 and B1 | [61](61_protein_context.md), [62](62_domain_context.md), [63](63_moving_context.md), [64](64_assay_context.md) | Follow one protein reference across copies, domains, frames and measurements. |
| A1, A2, F2 and M1 | [65](65_claim_coverage.md), [66](66_claim_profiles.md), [67](67_claim_frames.md) | Check claim scope, record identity and profile coverage on two copies and a moving selection. |
| B1 and B2, measured properties | [12](12_properties.md), [comparison controls](../../devguide/scientific_benchmarks.md#b2-property-and-variant-comparisons) | Name the blocking condition, preserve bounds under reversal and require a correlation before combining standard uncertainties. |
| M1, F3, B1 and B2 together | [5](05_folding.md#test-whether-two-records-concern-the-same-change) | Keep one interval and two distinct perturbations across copies. |
| E1 and E2, evidence changes | [6](06_evidence.md), [saved records](../../devguide/evidence/README.md) | Recover the same occurrences and revisit affected conclusions only. |
| D5, product evidence | [6](06_evidence.md#account-for-a-peptide-twice-in-one-reagent) | A repeated placement adds no measurement. |

**For discussion.** The [single-sequence prediction](../../devguide/scientific_benchmarks.md#single-sequence-profile),
[annotation prediction](../../devguide/scientific_benchmarks.md#a1-and-a2-annotation),
[representation](../../devguide/scientific_benchmarks.md#r1-representation-coverage)
and [design generation](../../devguide/protein_design.md#problem-classes)
benchmarks describe proposed exercises. They have no qualified
predictor or generator here.
