"""Inputs for the retrospective hPin1 WW analysis in lesson 26."""

import csv
from dataclasses import dataclass
from decimal import Decimal
from pathlib import Path

import proteinmt as pmt
from devguide.evidence.region_example import verified_path
from devguide.evidence.tim_family import read_panel

ROOT = Path(__file__).parent
REFERENCE = "PIN1_HUMAN/6-39"
ALIGNMENT = "f6d30adf28de3ee10b98982efcf75f0e036da227e6f90b5af743ad0f84c0bdec"
SUMMARY = "818ce0125177f0b95e4cae6881ac557e07d9e2ad4fff335ac162764092d8a993"


@dataclass(frozen=True, slots=True)
class SiteSummary:
    """Single-site rows from Dave et al. (2016), Tables 1 and 2, at 55 °C."""

    label: str
    tested: int
    reported: int
    consensus: int
    span: tuple[Decimal, Decimal] | None


def site_summaries() -> tuple[SiteSummary, ...]:
    """Read the outer limits of printed values and errors, in study order."""
    path = verified_path(ROOT / "ww_phi_summary.tsv", SUMMARY)
    with open(path, encoding="ascii", newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        return tuple(
            SiteSummary(
                row["label"],
                int(row["tested"]),
                int(row["reported"]),
                int(row["consensus"]),
                None
                if row["lower"] == "-"
                else (Decimal(row["lower"]), Decimal(row["upper"])),
            )
            for row in rows
        )


def ww_sampling() -> pmt.family.ConservationComparison:
    """Keep each domain occurrence distinct and group its vote by protein."""
    return domain_sampling("ww-famsa.sto", ALIGNMENT, REFERENCE)


def domain_sampling(filename, digest, reference):
    """Use the same sampling rules for the two archived domain alignments."""
    panel = read_panel(ROOT / filename, digest)
    domains = [
        pmt.family.AlignedRow(row.occurrence_id, row.aligned, row.occurrence_id)
        for row in panel
    ]
    profile = pmt.family.get_conservation_profile(
        domains, reference=reference, count_by="sample"
    )
    return pmt.family.review_family_sampling(
        profile,
        strata={row.occurrence_id: row.sample_id for row in panel},
        min_observed=1,
        min_coverage=0.75,
    )
