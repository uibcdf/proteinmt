"""Reopen two saved reviews after moving their directory."""

from pathlib import Path
from tempfile import TemporaryDirectory

from devguide.evidence.evidence_index import ResultId, SourceId
from devguide.evidence.index_example import example_index
from devguide.evidence.snapshot import load_evidence, save_evidence


def main():
    with TemporaryDirectory() as folder:
        original = Path(folder) / "original"
        original.mkdir()
        digest = save_evidence(example_index(), original / "reviews.json")
        moved = original.rename(Path(folder) / "moved")
        index = load_evidence(moved / "reviews.json", expected_sha256=digest)

    print("Verified snapshot SHA-256", digest)
    later = index.results[ResultId("after", "P-X")]
    first = index.results[later.revises]
    for entry in (first, later):
        difference = entry.result.difference
        value = "unknown" if difference is None else f"{difference:+g}"
        print(entry.identity.run_id, "observed difference", value)
    reading = SourceId("study-1", "reading", "record-X")
    print(
        "Reviews using record-X",
        [use.result_id.run_id for use in index.uses_of(reading)],
    )


if __name__ == "__main__":
    main()
