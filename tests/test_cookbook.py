"""Execute the examples that need no molecular system or checkout fixtures."""

import ast
import inspect
import re
from pathlib import Path

import pytest

import proteinmt as pmt

ROOT = Path(__file__).resolve().parents[1]
COURSE = ROOT / "docs" / "cookbook"


def _python_cells(document, *, before=None):
    content = document.read_text(encoding="utf-8")
    if before is not None:
        assert before in content
        content = content.split(before, 1)[0]
    return re.findall(r"^```python\n(.*?)^```", content, re.M | re.S)


@pytest.mark.parametrize(
    "document",
    [
        ROOT / "README.md",
        COURSE / "03_family.md",
        COURSE / "04_forms.md",
        COURSE / "12_properties.md",
        COURSE / "38_variant_effects.md",
        COURSE / "40_common_positions.md",
        COURSE / "41_paired_errors.md",
        COURSE / "46_label_revision.md",
        COURSE / "49_family_panel.md",
        COURSE / "59_property_series.md",
    ],
)
def test_installed_examples(document):
    cells = _python_cells(document)
    assert cells
    namespace = {}
    for cell in cells:
        exec(compile(cell, str(document), "exec"), namespace)


def test_single_sequence_lesson_without_checkout_or_structure():
    document = COURSE / "11_position_profile.md"
    namespace = {}
    for cell in _python_cells(document, before="## Add a structure later"):
        exec(compile(cell, str(document), "exec"), namespace)
    assert namespace["review"].coverage == 4 / 6


def test_every_public_function_has_a_direct_call_in_a_lesson():
    """Check actual Python calls, excluding mentions in prose and comments."""
    expected = set()
    for area in pmt.__all__:
        module = getattr(pmt, area)
        expected.update(
            f"pmt.{area}.{name}"
            for name in module.__all__
            if inspect.isfunction(getattr(module, name))
        )
    calls = set()
    for lesson in COURSE.glob("[0-9]*.md"):
        for cell in _python_cells(lesson):
            calls.update(
                ast.unparse(node.func)
                for node in ast.walk(ast.parse(cell))
                if isinstance(node, ast.Call)
            )
    assert expected <= calls, sorted(expected - calls)
