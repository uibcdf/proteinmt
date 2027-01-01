"""Descriptive controls for the two published folding studies in lesson 27."""

import csv
from collections import Counter
from decimal import Decimal
from itertools import combinations

import proteinmt as pmt
from devguide.evidence.pin_ww import STRUCTURE, load_2kcf
from devguide.evidence.region_example import verified_path
from devguide.evidence.ww_phi import ROOT, domain_sampling, site_summaries, ww_sampling

FN_ALIGNMENT = "dfcf794ec60a8063903e2593b01ce44f86b98bb9fd016e826ef0be9c9e398f0d"
FN_SUMMARY = "42c3962acd06809f184fa87530572a80b0a48e5cad1041897dd60407436e1e58"
# Tien et al. (2013), Table 1, theoretical maximum ASA in square angstroms.
MAX_AREA = dict(
    A=129,
    R=274,
    N=195,
    D=193,
    C=167,
    E=223,
    Q=225,
    G=104,
    H=224,
    I=197,
    L=201,
    K=236,
    M=224,
    F=240,
    P=159,
    S=155,
    T=172,
    W=285,
    Y=263,
    V=174,
)


def fn_sampling():
    return domain_sampling("fn3-famsa.sto", FN_ALIGNMENT, "CHIA1_BACCI/559-644")


def fn_rows():
    """Read the joint Table 1 and Table 2 summary, retaining the missing row."""
    path = verified_path(ROOT / "fn3_phi_summary.tsv", FN_SUMMARY)
    with open(path, encoding="ascii", newline="") as stream:
        return tuple(csv.DictReader(stream, delimiter="\t"))


def fn_observations(sampling):
    """Use the published percentage and the 1K85 numbering check."""
    result = {}
    for row in fn_rows():
        label = row["label"]
        # The two cloning residues precede the 86-letter native segment.
        position = int(label[1:]) - 3
        estimate = sampling.for_position(position)
        if estimate.before.reference_symbol != label[0]:
            raise ValueError("source residue differs from the deposited reference")
        if row["lower"] == "-" or estimate.status == "incomparable":
            continue
        area = int(row["area_pct"])
        span = Decimal(row["lower"]), Decimal(row["upper"])
        result[label] = (span, estimate, area, area)
    return result


AREA_SOURCE = "Tien et al. (2013), Table 1, theoretical ASA"


def reference_areas():
    """Ask MolSysMT for group names and attach the published area unit."""
    import molsysmt as msm
    import pyunitwizard as puw

    return {
        msm.convert(
            "amino_acids_1:" + code, to_form="string:amino_acids_3"
        ).upper(): puw.quantity(area, "angstrom**2")
        for code, area in MAX_AREA.items()
    }


def relative_ww_observations():
    """Recover the WW exposure ranges through the public API."""
    sampling = ww_sampling()
    env = pmt.family.project_family_environment(
        load_2kcf(),
        sampling.before,
        reference_sequence=STRUCTURE.sequence,
        family_start=2,
        molecule_type="peptide",
        structure_indices=tuple(range(20)),
        selection=list(range(2, 36)),
    )
    exposure = pmt.biophysics.review_exposure(
        env, reference_areas=reference_areas(), source=AREA_SOURCE
    )
    result = {}
    for row in site_summaries():
        site = env.for_group(int(row.label[1:]) - 4)
        if site.status != "identical" or site.reference_symbol != row.label[0]:
            raise ValueError("source residue differs from the structural reference")
        estimate = sampling.for_group(env, site.group_index)
        if row.span is None or estimate.status == "incomparable":
            continue
        area = exposure.for_group(site.group_index)
        if area.relative_indices != tuple(range(20)):
            raise ValueError("expected all 20 area measurements")
        low, high = area.relative_range
        result[row.label] = (row.span, estimate, low, high)
    return result


def paired_counts(observations):
    """Count the direction of the frequency difference for disjoint Φ spans."""
    counts = Counter()
    for (a, first, lo, hi), (b, second, left, right) in combinations(
        observations.values(), 2
    ):
        if hi < left or right < lo:
            continue
        counts["area"] += 1
        if a[1] < b[0]:
            lower, higher = first, second
        elif b[1] < a[0]:
            lower, higher = second, first
        else:
            counts["overlap"] += 1
            continue
        for method in ("before", "after"):
            low = getattr(lower, method).reference_frequency
            high = getattr(higher, method).reference_frequency
            direction = "higher" if high > low else "lower" if high < low else "tie"
            counts[method, direction] += 1
    return {
        name: (
            counts["area"],
            counts["overlap"],
            counts[name, "higher"],
            counts[name, "lower"],
            counts[name, "tie"],
        )
        for name in ("before", "after")
    }
