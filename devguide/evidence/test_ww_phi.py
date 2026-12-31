"""Cross-check the published site summary, family axes and molecular placement."""

import gzip
from collections import Counter
from decimal import Decimal
from fractions import Fraction

import pytest

import proteinmt as pmt
from devguide.evidence import pin_ww, ww_phi
from devguide.evidence.region_example import verified_path


def test_single_site_population_keeps_missing_and_mixed_results():
    rows = ww_phi.site_summaries()
    labels = {row.label: row for row in rows}
    assert len(rows) == len(labels) == 32
    assert sum(row.tested - row.reported for row in rows) == 18
    assert {row.label for row in rows if 0 < row.reported < row.tested} == {
        "K13",
        "R21",
        "H27",
        "A31",
        "S32",
        "W34",
    }
    assert {row.label for row in rows if row.reported and not row.consensus} == {
        "P8",
        "W11",
        "K13",
        "V22",
        "N30",
    }
    assert all(0 <= row.consensus <= row.reported <= row.tested for row in rows)
    assert all((row.span is None) == (row.reported == 0) for row in rows)
    assert all(row.span[0] <= row.span[1] for row in rows if row.span)
    # Table 1 at 55 °C. Retain both outer limits even for nonclassical values.
    assert labels["L7"].span == (Decimal("-0.20") - Decimal("0.04"), Decimal("0.32"))
    assert labels["S16"].span == (Decimal("1.18"), Decimal("2.56") + Decimal("0.02"))
    assert labels["T29"].span == (Decimal("0.43"), Decimal("0.80"))
    assert labels["S19"].span == (Decimal("1.39"), Decimal("1.41"))
    assert labels["R21"].tested == 3 and labels["R21"].reported == 2


def test_alignment_preserves_seed_occurrences_and_changes_only_the_weights():
    pytest.importorskip("Bio")
    seed = verified_path(
        ww_phi.ROOT / "PF00397.34-seed.sto",
        "fc863a8ffd49b5004fcecaae02d789b10c64803fcf36fddeb3accc752c9a2509",
    )
    lines = open(seed, encoding="ascii").read().splitlines()
    source = {
        line.split()[0]: line.split()[1].replace(".", "").replace("-", "").upper()
        for line in lines
        if line and line[0] not in "#/"
    }
    accessions = {
        line.split()[1]: line.split()[3]
        for line in lines
        if line.startswith("#=GS ") and " AC " in line
    }
    assert len(source) == len(accessions) == 404
    assert len(set(accessions.values())) == 358
    assert ww_phi.REFERENCE not in source
    source[ww_phi.REFERENCE] = pin_ww.STRUCTURE.sequence[2:]
    accessions[ww_phi.REFERENCE] = "Q13526"
    sampling = ww_phi.ww_sampling()
    assert sampling.before is sampling.after
    assert sampling.sampling.strata == accessions
    assert {
        row.occurrence_id: row.aligned.replace("-", "") for row in sampling.before.rows
    } == source
    assert sampling.before.reference_sequence == pin_ww.STRUCTURE.sequence[2:]
    assert sampling.sampling.n_strata == 359
    assert sampling.for_position(13).before.column.observed == 2
    assert sampling.for_position(13).status == "incomparable"
    assert sampling.for_position(13).delta_reference_frequency is None
    # Count the L7 column directly from the aligned strings and accession IDs.
    column = sampling.before.reference_columns[1]
    assert column == 1
    votes = Counter(accessions.values())
    hits = [r.occurrence_id for r in sampling.before.rows if r.aligned[column] == "L"]
    weight = sum(Fraction(1, votes[accessions[k]]) for k in hits)
    assert len(hits) == weight == 7
    assert sampling.for_position(1).before.reference_frequency == Fraction(7, 405)
    assert sampling.for_position(1).after.reference_frequency == Fraction(7, 359)


def test_source_labels_match_deposit_and_selected_models():
    pytest.importorskip("Bio")
    pytest.importorskip("molsysmt")
    pytest.importorskip("mdtraj")
    with gzip.open(pin_ww.PDB_PATH, "rt", encoding="ascii") as stream:
        line = next(line for line in stream if line.startswith("DBREF"))
    fields = line.split()
    assert fields[2:5] == ["A", "3", "36"] and fields[-2:] == ["6", "39"]
    assert fields[6] == "Q13526"
    sampling = ww_phi.ww_sampling()
    env = pmt.family.project_family_environment(
        pin_ww.load_2kcf(),
        sampling.before,
        reference_sequence=pin_ww.STRUCTURE.sequence,
        family_start=2,
        selection=[30, 3, 15, 3, 2],
        structure_indices=[1, 0, 1],
        molecule_type="peptide",
    )
    for label, group, col in (
        ("K6", 2, 0),
        ("L7", 3, 1),
        ("S19", 15, 18),
        ("W34", 30, 38),
    ):
        site = env.for_group(group)
        assert site.status == "identical"
        assert site.reference_symbol + str(int(site.group_id) + 3) == label
        assert site.column_index == col and site.family_position == group - 2
        assert site.environment.sasa.structure_indices == (1, 0)
        assert sampling.for_group(env, group).before.column is site.column
