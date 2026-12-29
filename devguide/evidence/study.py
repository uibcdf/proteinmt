"""Trusted reference and occurrence checks for the four published examples."""

import hashlib
import json
from collections.abc import Mapping
from pathlib import Path

OBSERVATIONS = Path(__file__).with_name("observations.json")
SOURCE_SHA256 = "d6714db12f64df62dd6cb4b7b8558f4ce7ca37d83b5d900143e97a9c204161ac"


def unique_fields(pairs):
    """Reject ambiguous JSON objects before accepting any field value."""
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise ValueError("duplicate JSON field")
    return obj


def sample():
    """Return a fresh copy of the independently pinned study records."""
    raw = OBSERVATIONS.read_bytes()
    if hashlib.sha256(raw).hexdigest() != SOURCE_SHA256:
        raise ValueError("changed reference fixture")
    return json.loads(raw)


def check_inputs(key, inputs, expected):
    """Check a supplied occurrence against the original before interpreting it."""
    if not isinstance(inputs, Mapping):
        raise TypeError(f"{key}: expected a mapping of input fields")
    inner_id = "occurrence" if "occurrence" in expected else "assay"
    if inputs.get(inner_id) != key:
        raise ValueError(f"{key}: inconsistent {inner_id}")
    if inputs.keys() != expected.keys():
        raise ValueError(f"{key}: changed fields")
    for field, value in expected.items():
        observed = inputs[field]
        if type(observed) is not type(value) or observed != value:
            raise ValueError(f"{key}: changed {field}")
