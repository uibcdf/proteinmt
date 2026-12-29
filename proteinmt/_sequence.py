"""Protein alphabet and reference checks shared by sequence-based reports."""

from numbers import Integral
from string import ascii_uppercase

from proteinmt.variant import ProteinForm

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
    if not isinstance(reference, ProteinForm):
        raise TypeError("expected a reference ProteinForm")
    _check_reference_sequence(reference.sequence)


def _check_position(position, sequence):
    if isinstance(position, bool) or not isinstance(position, Integral):
        raise TypeError("expected an integer reference position")
    if not 0 <= position < len(sequence):
        raise ValueError("position outside the reference sequence")
