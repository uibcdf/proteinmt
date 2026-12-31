"""Protein alphabet and reference checks shared by sequence-based reports."""

from numbers import Integral
from string import ascii_uppercase

_ALPHABET = frozenset(ascii_uppercase + "-")
_UNRESOLVED = frozenset("BJXZ")
RESOLVED_SYMBOLS = _ALPHABET.difference(_UNRESOLVED, "-")


def _check_reference_sequence(sequence):
    if (
        not isinstance(sequence, str)
        or not sequence
        or set(sequence).difference(ascii_uppercase)
    ):
        raise ValueError("supply an ungapped uppercase reference sequence")


def _check_reference(reference):
    from proteinmt.variant import ProteinForm

    if not isinstance(reference, ProteinForm):
        raise TypeError("expected a reference ProteinForm")
    _check_reference_sequence(reference.sequence)


def _check_position(position, sequence):
    if isinstance(position, bool) or not isinstance(position, Integral):
        raise TypeError("expected an integer reference position")
    if not 0 <= position < len(sequence):
        raise ValueError("position outside the reference sequence")


def _check_interval(source, start, stop):
    _check_sequence_interval(source.sequence, start, stop)


def _check_sequence_interval(sequence, start, stop):
    for bound in (start, stop):
        if isinstance(bound, bool) or not isinstance(bound, Integral):
            raise TypeError("expected integer interval boundaries")
    if not 0 <= start < stop <= len(sequence):
        raise ValueError("expected a nonempty interval within the source sequence")


def _check_form_ids(forms):
    seen = {}
    for form in forms:
        if seen.setdefault(form.form_id, form) != form:
            raise ValueError(f"inconsistent protein form {form.form_id!r}")
