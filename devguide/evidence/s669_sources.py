"""Check the two S669 archives against each other on the published direct rows."""

import csv
import io
from decimal import Decimal
from zipfile import ZipFile

from devguide.evidence import ddg_benchmark as benchmark
from devguide.evidence.region_example import verified_path

ZENODO = "392dbe603b02044d1a33512f1fb61b9f1bd0300a1e08b39b59afe83d14e9f138"
PUBLISHED = "f75a1ca21bbc5d30901332d8d12888f53c600add54a212fad9267fbbc138bd60"


def _index(reader):
    entries = {}
    for row in reader:
        key = row["Protein"].upper(), row["PDB_Mut"]
        if key in entries:
            raise ValueError("duplicate S669 entry")
        entries[key] = row
    return entries


def _value(text):
    if not text:
        return None
    value = Decimal(text)
    if not value.is_finite():
        raise ValueError("nonfinite value")
    return value


def compare(published, archive):
    """Verify prediction identity and reproduce the available-row calculation."""
    left, right = _index(published), _index(archive)
    if left.keys() != right.keys():
        raise ValueError("different S669 population")
    differences = []
    errors = {method: [] for method in benchmark.METHODS}
    for key, original in left.items():
        other = right[key]
        measured = _value(original["Experimental_DDG_dir"])
        checked = _value(other["DDG_checked_dir"])
        if measured is None or checked is None:
            raise ValueError("missing measurement")
        if measured != checked:
            differences.append(abs(checked - measured))
        for method in errors:
            name = method + "_dir"
            value = _value(original[name])
            if value != _value(other[name]):
                raise ValueError("different direct estimate")
            if value is not None:
                errors[method].append(abs(value - measured))
    return {
        "rows": len(left),
        "changed_labels": len(differences),
        "maximum_label_difference": max(differences, default=Decimal("0")),
        "direct": {
            method: (
                len(values),
                sum(values),
                sum(values) / len(values) if values else None,
            )
            for method, values in errors.items()
        },
    }


def replay(zenodo, archive):
    """Use only the CSV member of the original deposit, with both digests checked."""
    import hashlib

    with ZipFile(verified_path(zenodo, ZENODO)) as source:
        content = source.read("S669/S669.csv")
    if hashlib.sha256(content).hexdigest() != PUBLISHED:
        raise ValueError("different Zenodo CSV")
    with open(verified_path(archive, benchmark.ORIGINAL), encoding="utf-8") as other:
        return compare(
            csv.DictReader(io.StringIO(content.decode("utf-8"))), csv.DictReader(other)
        )
