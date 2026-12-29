"""Single-file snapshots of the offline ProteinMT evidence study."""

import hashlib
import json
import math
import os
import re
import stat
from collections.abc import Mapping
from dataclasses import fields, is_dataclass
from datetime import date
from pathlib import Path
from tempfile import NamedTemporaryFile
from types import MappingProxyType, UnionType
from typing import Literal, Union, get_args, get_origin

from devguide.evidence.evidence_index import (
    EvidenceIndex,
    ResultId,
    StudyResult,
    index_evidence,
)
from devguide.evidence.reagent_review import MappedForms, ReagentReview
from devguide.evidence.revision_review import Review
from devguide.evidence.study import unique_fields
from proteinmt.family import ConservationProfile, get_conservation_profile
from proteinmt.variant import (
    Contrast,
    FormComparison,
    Observation,
    compare_forms,
    review_contrast,
    review_observation,
)

SCHEMA = "proteinmt.evidence-study@1"
MAX_BYTES = 8 * 1024 * 1024

# Only these study outputs can select a decoder. No names are imported from JSON.
_KINDS = {
    "family_profile": ConservationProfile,
    "form_comparison": FormComparison,
    "observation": Observation,
    "contrast": Contrast,
    "mapped_forms": MappedForms,
    "reagent_review": ReagentReview,
    "map_review": Review,
}
_NAMES = {cls: name for name, cls in _KINDS.items()}


def _json_value(value):
    if isinstance(value, date):
        return value.isoformat()
    if isinstance(value, MappingProxyType):
        return dict(value)
    if is_dataclass(value):
        return {f.name: getattr(value, f.name) for f in fields(value)}
    raise TypeError(f"unsupported study value {type(value).__name__}")


def _encode(entry):
    result = entry.result
    return {
        "identity": entry.identity,
        "source_scope": entry.source_scope,
        "revises": entry.revises,
        "kind": _NAMES[type(result)],
        "result": result._asdict() if isinstance(result, MappedForms) else result,
    }


def _object(value, expected):
    if not isinstance(value, dict) or value.keys() != set(expected):
        raise ValueError("missing or unexpected object fields")


def _decode(expected, value):
    """Restore only the field types used by the fixed study records."""
    origin, args = get_origin(expected), get_args(expected)
    # Before Python 3.14, Literal[...] | None uses typing.Union.
    if origin in (UnionType, Union) and len(args) == 2 and args[1] is type(None):
        return None if value is None else _decode(args[0], value)
    if origin is Literal and isinstance(value, str) and value in args:
        return value
    if expected in (str, int) and type(value) is expected:
        return value
    if expected is float and type(value) in (int, float) and math.isfinite(value):
        return value
    if expected is date and type(value) is str:
        parsed = date.fromisoformat(value)
        if parsed.isoformat() == value:
            return parsed
    if origin is tuple and isinstance(value, list):
        if len(args) == 2 and args[1] is Ellipsis:
            return tuple(_decode(args[0], item) for item in value)
        if len(args) == len(value):
            return tuple(_decode(t, item) for t, item in zip(args, value, strict=True))
    if origin is Mapping and args == (str, int) and isinstance(value, dict):
        return MappingProxyType({k: _decode(int, v) for k, v in value.items()})
    if expected is MappedForms:
        _object(value, MappedForms._fields)
        return MappedForms(
            **{
                name: _decode(kind, value[name])
                for name, kind in MappedForms.__annotations__.items()
            }
        )
    if is_dataclass(expected):
        model = fields(expected)
        _object(value, (f.name for f in model))
        result = expected(
            **{f.name: _decode(f.type, value[f.name]) for f in model if f.init}
        )
        for f in model:
            if not f.init and value[f.name] != getattr(result, f.name):
                raise ValueError(f"changed {f.name}")
        return result
    raise ValueError(f"invalid value for {expected}")


def _check_summary(result):
    """Check local conclusions against the inputs held in this result."""
    if isinstance(result, Review):
        # The constructor checks recorded map outcomes without reading map bytes.
        return
    if isinstance(result, ReagentReview):
        result = result.whole
    if isinstance(result, MappedForms):
        forms = result.comparison
        missing = forms.reference.sequence is None or forms.alternate.sequence is None
        if (result.positions is None) != missing:
            raise ValueError("inconsistent form position availability")
        result = forms
    if isinstance(result, FormComparison):
        expected = compare_forms(result.reference, result.alternate)
    elif isinstance(result, Observation):
        expected = review_observation(result.form, result.readout, result.reading)
    elif isinstance(result, Contrast):
        expected = review_contrast(
            result.forms.reference,
            result.forms.alternate,
            readout=result.reference.readout,
            reference_reading=result.reference.reading,
            alternate_reading=result.alternate.reading,
            forecast=result.forecast,
        )
    elif isinstance(result, ConservationProfile):
        if not result.rows or len(result.rows[0].aligned) != len(
            result.occurrence_columns
        ):
            raise ValueError("inconsistent profile width")
        expected = get_conservation_profile(
            result.rows, reference=result.reference, count_by=result.count_by
        )
    else:
        raise TypeError("unsupported study result")
    if result != expected:
        raise ValueError("inconsistent study summary")


def _read_entry(item):
    _object(item, {"identity", "source_scope", "revises", "kind", "result"})
    kind = item["kind"]
    if not isinstance(kind, str) or kind not in _KINDS:
        raise ValueError("unknown result kind")
    result = _decode(_KINDS[kind], item["result"])
    _check_summary(result)
    return StudyResult(
        _decode(ResultId, item["identity"]),
        result,
        source_scope=item["source_scope"],
        revises=_decode(ResultId | None, item["revises"]),
    )


def _nonfinite(value):
    raise ValueError(f"nonfinite JSON number {value}")


def _read(raw):
    try:
        doc = json.loads(
            raw.decode("utf-8"),
            object_pairs_hook=unique_fields,
            parse_constant=_nonfinite,
        )
    except RecursionError as exc:
        raise ValueError("snapshot nesting is too deep") from exc
    _object(doc, {"schema", "results"})
    if doc["schema"] != SCHEMA or not isinstance(doc["results"], list):
        raise ValueError("unsupported evidence study schema or results")
    entries = []
    for i, item in enumerate(doc["results"]):
        try:
            entries.append(_read_entry(item))
        except (ValueError, TypeError, OverflowError) as exc:
            raise ValueError(f"results[{i}]: {exc}") from exc
    return index_evidence(entries)


def save_evidence(index: EvidenceIndex, path: str | Path) -> str:
    """Publish a new local snapshot and return its SHA-256 for separate retention."""
    if not isinstance(index, EvidenceIndex):
        raise TypeError("expected an EvidenceIndex")
    document = {
        "schema": SCHEMA,
        "results": [_encode(entry) for entry in index.results.values()],
    }
    text = json.dumps(
        document, default=_json_value, allow_nan=False, sort_keys=True, indent=2
    )
    raw = (text + "\n").encode("utf-8")
    if len(raw) > MAX_BYTES:
        raise ValueError("snapshot exceeds the study size limit")
    if _read(raw) != index:
        raise ValueError("inconsistent evidence index")
    path = Path(path)
    # Publish only completed files. An existing name is never replaced.
    with NamedTemporaryFile(dir=path.parent) as temp:
        temp.write(raw)
        temp.flush()
        os.link(temp.name, path)
    return hashlib.sha256(raw).hexdigest()


def _open_local(name, flags):
    # On POSIX a replacement between the path check and open must not
    # redirect the read or leave a reader waiting on a named pipe.
    flags |= getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0)
    return os.open(name, flags)


def load_evidence(path: str | Path, *, expected_sha256: str) -> EvidenceIndex:
    """Verify the exact local file before parsing it. Resolve no external references."""
    if not isinstance(expected_sha256, str) or not re.fullmatch(
        "[0-9a-f]{64}", expected_sha256
    ):
        raise ValueError("expected_sha256 must be a lowercase SHA-256 digest")
    path = Path(path)
    if path.is_symlink() or not path.is_file():
        raise ValueError("expected a local regular file")
    with open(path, "rb", opener=_open_local) as stream:
        if not stat.S_ISREG(os.fstat(stream.fileno()).st_mode):
            raise ValueError("expected a local regular file")
        raw = stream.read(MAX_BYTES + 1)
    if len(raw) > MAX_BYTES:
        raise ValueError("snapshot exceeds the study size limit")
    if hashlib.sha256(raw).hexdigest() != expected_sha256:
        raise ValueError("snapshot SHA-256 mismatch")
    return _read(raw)
