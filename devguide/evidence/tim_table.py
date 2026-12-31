"""Audit the printed comparisons in one historical TIM table."""

import xml.etree.ElementTree as ET
from dataclasses import dataclass
from decimal import Decimal

from devguide.evidence.region_example import verified_path

SOURCE = "49c779de2f247690834fc7f06369d22e91cde8eeff03909cc500f7e6472cd5f1"


@dataclass(frozen=True)
class Record:
    label: str
    status: str
    midpoint: Decimal | None = None
    difference: Decimal | None = None
    activity: Decimal | None = None
    display_error: Decimal | None = None


def _record(row):
    cells = ["".join(cell.itertext()).strip() for cell in row]
    name, midpoint, delta, activity = cells[0], cells[2], cells[3], cells[5]
    if midpoint in ("DNEj", "DNE", "ND"):
        status = midpoint[:3]
        if delta != status or activity != status:
            raise ValueError("inconsistent missing entries")
        return Record(name, status)
    central, error = activity.split("×10")[0].split("±")
    exponent = int(row[5].find("sup").text)
    return Record(
        name,
        "reported",
        Decimal(midpoint),
        None if delta == "—" else Decimal(delta.replace("−", "-")),
        Decimal(central).scaleb(exponent),
        Decimal(error).scaleb(exponent),
    )


def read_table(path):
    """Preserve source order, including named controls and absent data."""
    root = ET.parse(verified_path(path, SOURCE))
    table = root.find(".//table-wrap[@id='T1']")
    rows = table.findall(".//tr")[2:]
    records = tuple(_record(row) for row in rows if len(row) == 11 and row[2].text)
    if len({row.label for row in records}) != len(records):
        raise ValueError("duplicate record")
    if records[0].label != "S.c. TIM" or records[0].difference is not None:
        raise ValueError("unexpected baseline")
    return records


def check_differences(records):
    """Compare printed central values with the printed differences in kelvin."""
    reference = records[0]
    return {
        row.label: row.midpoint - reference.midpoint - row.difference
        for row in records[1:]
        if row.status == "reported"
        and row.midpoint - reference.midpoint != row.difference
    }


def compatible_range(reference: Record, row: Record) -> tuple[Decimal, Decimal] | None:
    """Intersect the two display intervals assuming nearest-place rounding.

    Include ties at both endpoints. This is a compatibility check on printed
    figures. It provides neither an uncertainty estimate nor the raw data.
    """
    if reference.midpoint is None or row.midpoint is None or row.difference is None:
        raise ValueError("three printed numbers are required")

    def radius(number):
        return Decimal("0.5").scaleb(number.as_tuple().exponent)

    delta = row.midpoint - reference.midpoint
    tolerance = radius(row.midpoint) + radius(reference.midpoint)
    lo = max(delta - tolerance, row.difference - radius(row.difference))
    hi = min(delta + tolerance, row.difference + radius(row.difference))
    return (lo, hi) if lo <= hi else None
