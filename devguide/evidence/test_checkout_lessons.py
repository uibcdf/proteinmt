"""Run the molecular and study lessons from the repository checkout."""

import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
COURSE = ROOT / "docs" / "cookbook"


@pytest.mark.parametrize(
    "lesson",
    [
        "01_regions.md",
        "02_models.md",
        "05_folding.md",
        "06_evidence.md",
        "07_tim_family.md",
        "08_domains.md",
        "09_doublecortin.md",
        "10_function.md",
        "11_position_profile.md",
        "13_disorder.md",
        "14_installed_disorder.md",
        "15_myoglobin.md",
        "16_pin_ww.md",
        "17_ww_substitution.md",
        "18_ddg_benchmark.md",
        "19_proteoforms.md",
        "20_design_review.md",
        "21_proteoform_ddg.md",
        "22_folding_context.md",
        "23_myoglobin_contrasts.md",
        "24_folding_regions.md",
        "25_regional_coverage.md",
        "26_phi_conservation.md",
        "27_relative_exposure.md",
        "28_disorder_panel.md",
        "29_stability_sources.md",
        "30_enzyme_review.md",
        "31_peptide_product.md",
        "32_folding_record.md",
        "33_family_archives.md",
        "34_early_archive.md",
        "35_component_reviews.md",
        "36_enzyme_table.md",
        "37_feature_sites.md",
        "39_folding_group.md",
        "42_ww_specimens.md",
        "43_model_axes.md",
        "44_fluorescence.md",
        "45_reader_packet.md",
        "47_profile_copies.md",
        "48_profile_frames.md",
        "50_archive_context.md",
        "51_structure_summary.md",
        "52_frame_changes.md",
        "53_deposit_numbers.md",
        "54_coordinate_history.md",
        "55_protection_context.md",
        "56_protein_exposure.md",
        "57_model_exposure.md",
        "58_copy_exposure.md",
        "60_property_context.md",
        "61_protein_context.md",
        "62_domain_context.md",
        "63_moving_context.md",
        "64_assay_context.md",
        "65_claim_coverage.md",
        "66_claim_profiles.md",
        "67_claim_frames.md",
    ],
)
def test_checkout_lesson(lesson):
    path = COURSE / lesson
    cells = re.findall(
        r"^```python\n(.*?)^```", path.read_text(encoding="utf-8"), re.M | re.S
    )
    assert cells
    namespace = {}
    for cell in cells:
        exec(compile(cell, str(path), "exec"), namespace)


def test_every_study_command_has_a_course_lesson():
    command = re.compile(r"^python -m (devguide\.evidence\.\w+)$", re.M)
    expected = command.findall((ROOT / "README.md").read_text(encoding="utf-8"))
    examples = {
        f"devguide.evidence.{path.stem}"
        for path in Path(__file__).parent.glob("*.py")
        if not path.name.startswith("test_")
        and path.name != "offline_guard.py"
        and re.search(
            r"""^if __name__ == ["']__main__["']:""",
            path.read_text(encoding="utf-8"),
            re.M,
        )
    }
    index = (COURSE / "README.md").read_text(encoding="utf-8")
    covered = []
    for lesson in COURSE.glob("[0-9]*.md"):
        assert f"]({lesson.name})" in index
        covered.extend(command.findall(lesson.read_text(encoding="utf-8")))
    assert examples and sorted(covered) == sorted(expected) == sorted(examples)
