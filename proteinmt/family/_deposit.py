"""Read the depositor's numbering alongside an existing molecular correspondence."""

from collections import Counter
from collections.abc import Mapping
from dataclasses import dataclass
from numbers import Integral
from typing import Literal

from proteinmt._display import _summary
from proteinmt._recording import _operation
from proteinmt._sequence import RESOLVED_SYMBOLS, _check_position
from proteinmt.family._family_environment import (
    ChainPlacement,
    FamilyEnvironment,
    _copy_match,
)
from proteinmt.variant import _require_text


@dataclass(frozen=True, slots=True)
class DepositedPosition:
    """One declared monomer, its numbering and the result of a separate chain map."""

    deposit_index: int
    name: str | None
    alternative_names: tuple[str, ...]
    label_sequence_id: str | None
    pdb_sequence_id: str | None
    author_sequence_id: str | None
    insertion_code: str | None
    numbering_status: str
    reference_position: int | None
    status: str
    group_index: int | None


@dataclass(frozen=True, slots=True)
class DepositedChain:
    """Declared positions on one explicitly identified molecular copy."""

    placement: ChainPlacement
    rows: tuple[DepositedPosition, ...]
    issue: str | None

    def for_label(
        self,
        label: str,
        *,
        numbering: Literal["author", "pdb", "label"],
        insertion_code: str | None = None,
    ) -> tuple[DepositedPosition, ...]:
        """Return every exact match. Never decide a repeated label by row order."""
        _require_text("label", label)
        if numbering not in ("author", "pdb", "label"):
            raise ValueError("numbering must be author, pdb or label")
        if insertion_code is not None:
            _require_text("insertion_code", insertion_code)
        if numbering == "label":
            if insertion_code is not None:
                raise ValueError("label sequence IDs have no insertion code")
            return tuple(row for row in self.rows if row.label_sequence_id == label)
        return tuple(
            row
            for row in self.rows
            if getattr(row, numbering + "_sequence_id") == label
            and row.insertion_code == insertion_code
            and row.numbering_status != "ambiguous"
        )

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            chain_index=self.placement.chain.chain_index,
            chain_id=self.placement.chain_id,
            declared=len(self.rows),
            issues=self.issue,
            placements=dict(Counter(r.status for r in self.rows)),
        )


@dataclass(frozen=True, slots=True)
class DepositReview:
    """An existing family environment and an independently supplied declaration."""

    environment: FamilyEnvironment
    source: str
    reference_start: int | None
    chains: tuple[DepositedChain, ...]

    def for_chain(self, chain_index: int) -> DepositedChain:
        if isinstance(chain_index, bool) or not isinstance(chain_index, Integral):
            raise TypeError("expected an integer chain index")
        for chain in self.chains:
            if chain.placement.chain.chain_index == chain_index:
                return chain
        raise ValueError("chain outside the loaded projection")

    def for_position(self, position: int) -> tuple[DepositedPosition | None, ...]:
        """One row per copy. None means this declaration cannot cover the position."""
        _check_position(position, self.environment.reference_sequence)
        i = position - (self.reference_start or 0)
        return tuple(
            c.rows[i] if c.issue is None and 0 <= i < len(c.rows) else None
            for c in self.chains
        )

    def for_group(self, group_index: int) -> DepositedPosition | None:
        """Trace a selected identical pair back to its declared position."""
        site = self.environment.for_group(group_index)
        if site.status != "identical":
            return None
        chain = self.for_chain(site.chain_index)
        i = site.reference_position - (self.reference_start or 0)
        if chain.issue is not None or not 0 <= i < len(chain.rows):
            return None
        row = chain.rows[i]
        if row.group_index != group_index or row.status != "identical":
            raise ValueError("selected site differs from the complete chain map")
        return row

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            source=self.source,
            chains=len(self.chains),
            linked=sum(c.issue is None for c in self.chains),
        )


def _monomer(row, index):
    if (
        not isinstance(row, Mapping)
        or type(row.get("reference_index")) is not int
        or row["reference_index"] != index
    ):
        raise ValueError("expected an ordered deposited reference axis")
    fields = (
        "name",
        "label_sequence_id",
        "pdb_sequence_id",
        "author_sequence_id",
        "insertion_code",
    )
    if not all(
        k in row and (row[k] is None or isinstance(row[k], str) and row[k].strip())
        for k in fields
    ):
        raise ValueError("invalid or missing deposited monomer fields")
    status = row.get("numbering_status")
    if status not in ("available", "partial", "unavailable", "ambiguous"):
        raise ValueError("invalid deposited numbering status")
    if status in ("ambiguous", "unavailable") and any(
        row[k] is not None for k in fields[2:]
    ):
        raise ValueError("unsupported numbering has a supplied identifier")
    if status == "available" and (
        row["pdb_sequence_id"] is None or row["author_sequence_id"] is None
    ):
        raise ValueError("incomplete available numbering")
    if status == "partial" and (
        all(row[k] is None for k in fields[2:])
        or all(row[k] is not None for k in ("pdb_sequence_id", "author_sequence_id"))
    ):
        raise ValueError("inconsistent partial numbering")
    alternatives = row.get("alternative_names", ())
    if (
        not isinstance(alternatives, (tuple, list))
        or not all(isinstance(name, str) and name.strip() for name in alternatives)
        or (row["name"] is None) != (len(alternatives) > 1)
        or len(alternatives) == 1
    ):
        raise ValueError("invalid alternative monomers")
    return row["name"], tuple(alternatives), *(row[k] for k in fields[1:]), status


def _chain(placement, declared, sequence, start, conversions):
    label = placement.chain_id
    if label is None or label not in declared:
        return DepositedChain(
            placement,
            (),
            "missing_chain_id" if label is None else "missing_declaration",
        )
    rows = declared[label]
    if not isinstance(rows, (tuple, list)) or not rows:
        raise ValueError("expected a nonempty deposited chain")
    fields = tuple(_monomer(row, i) for i, row in enumerate(rows))
    names = tuple(row[0] for row in fields)
    offset = start or 0
    issue = None
    if None in names:
        issue = "alternative_monomers"
    elif any(
        len(name) != 3 or not name.isascii() or not name.isalpha() for name in names
    ):
        issue = "unsupported_monomer"
    elif (start is None and len(rows) != len(sequence)) or offset + len(rows) > len(
        sequence
    ):
        issue = "different_length"
    else:
        if names not in conversions:
            from proteinmt._providers import molecular_tools

            msm = molecular_tools()
            try:
                conversions[names] = msm.convert(
                    "amino_acids_3:" + "".join(name.title() for name in names),
                    to_form="string:amino_acids_1",
                )
            except msm.ArgumentError:
                # A document may contain a component for which MolSysMT has
                # no unambiguous sequence projection. Keep the other copies.
                conversions[names] = None
        letters = conversions[names]
        if (
            letters is None
            or len(letters) != len(names)
            or not set(letters) <= RESOLVED_SYMBOLS
        ):
            issue = "unresolved_sequence"
        elif sequence[offset : offset + len(rows)] != letters:
            issue = "different_sequence"
    result = []
    for i, values in enumerate(fields):
        position = i + offset if issue is None else None
        status, group = (
            _copy_match(placement, sequence, position)
            if issue is None
            else (issue, None)
        )
        result.append(DepositedPosition(i, *values, position, status, group))
    return DepositedChain(placement, tuple(result), issue)


def review_deposited_sequence(
    environment: FamilyEnvironment,
    declaration: Mapping[str, object],
    *,
    source: str,
    reference_start: int | None = None,
    return_recorda: bool = False,
) -> DepositReview | tuple[DepositReview, object]:
    """Join MolSysMT's deposited_sequence@1 to existing copies with matching IDs.

    Use the exact complete sequence or specify the declared interval start.
    An unavailable or incompatible declaration remains unplaced. Numbering
    and correspondence alone cannot establish the origin of coordinates.
    """
    from proteinmt.family._evidence_arguments import deposit_request

    with _operation(
        "family.review_deposited_sequence",
        "deposited_sequence",
        return_recorda,
        inputs=lambda: {"source": source if isinstance(source, str) else None},
        parameters={
            "reference_start": reference_start,
            "schema": "molsysmt.deposited_sequence@1",
        },
        omit=("environment", "declaration"),
    ) as run:
        declared = deposit_request(environment, declaration, source, reference_start)
        conversions = {}
        sequence = environment.reference_sequence
        chains = tuple(
            _chain(p, declared, sequence, reference_start, conversions)
            for p in environment.placements
        )
        result = DepositReview(environment, source, reference_start, chains)
        if run is not None and run.captures_outputs:
            run.output(
                "deposit",
                {
                    "reference_length": len(sequence),
                    "chains": len(chains),
                    "chain_indices": [c.placement.chain.chain_index for c in chains]
                    if len(chains) <= 32
                    else None,
                    "converted_sequences": sum(
                        value is not None for value in conversions.values()
                    ),
                    "rejected_sequences": sum(
                        value is None for value in conversions.values()
                    ),
                    "provider": "molsysmt.convert" if conversions else None,
                    "chain_issues": dict(Counter(c.issue for c in chains if c.issue)),
                    "placements": dict(
                        Counter(r.status for c in chains for r in c.rows)
                    ),
                    "numbering": dict(
                        Counter(r.numbering_status for c in chains for r in c.rows)
                    ),
                },
                structured=True,
            )
    return result if run is None else run.result(result)
