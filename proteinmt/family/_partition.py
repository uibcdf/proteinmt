"""Audit supplied family annotations across a declared protein inventory."""

from collections import defaultdict
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field

from proteinmt._display import _summary
from proteinmt._recording import _operation

_Blocks = tuple[tuple[str, ...], ...]


def _repeated_sequences(sequences):
    identities = defaultdict(list)
    for key, letters in sequences.items():
        identities[letters].append(key)
    return tuple(
        sorted(tuple(sorted(ids)) for ids in identities.values() if len(ids) > 1)
    )


@dataclass(frozen=True, slots=True)
class FamilyPartition:
    """Connected annotations and exact sequence repeats, kept as separate checks."""

    source: str
    annotations: Mapping[str, frozenset[str]]
    development: frozenset[str] | None
    evaluation: frozenset[str]
    sequences: Mapping[str, str] | None = field(repr=False)
    blocks: _Blocks
    unassigned: tuple[str, ...]
    repeated_sequences: _Blocks | None

    @property
    def shared_blocks(self) -> _Blocks | None:
        """All proteins linked across the split, including indirect family links."""
        return self._crossing(self.blocks)

    @property
    def shared_sequences(self) -> _Blocks | None:
        """Crossing literal sequence matches, or None when the check is unavailable."""
        return self._crossing(self.repeated_sequences)

    def _crossing(self, blocks):
        if self.development is None or blocks is None:
            return None
        return tuple(
            block
            for block in blocks
            if self.development.intersection(block)
            and self.evaluation.intersection(block)
        )

    def block_for(self, protein_id: str) -> tuple[str, ...] | None:
        """Recover the connected proteins. An unannotated member has no block."""
        if protein_id not in self.annotations:
            raise KeyError(protein_id)
        return next((block for block in self.blocks if protein_id in block), None)

    @property
    def issues(self) -> tuple[str, ...]:
        issues = []
        if self.development is None:
            issues.append("unknown_development")
        if self.unassigned:
            issues.append("missing_families")
        if self.shared_blocks:
            issues.append("shared_families")
        if self.sequences is None:
            issues.append("unknown_sequences")
        if self.shared_sequences:
            issues.append("shared_sequences")
        return tuple(issues)

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            proteins=len(self.annotations),
            blocks=len(self.blocks),
            unassigned=len(self.unassigned),
            issues=self.issues,
        )


def review_family_partition(
    annotations: Mapping[str, Iterable[str]],
    *,
    source: str,
    development: Iterable[str] | None = None,
    evaluation: Iterable[str] | None = None,
    sequences: Mapping[str, str] | None = None,
    return_recorda: bool = False,
) -> FamilyPartition | tuple[FamilyPartition, object]:
    """Find shared family annotations and exact letters in a supplied inventory.

    Provide every protein, using an empty collection for a missing annotation.
    A protein carrying two families links their other members transitively.
    Omit both sets for a descriptive evaluation panel with unknown development.
    A clean comparison cannot establish an independent evolutionary sample.
    """
    from proteinmt._providers import family_graphs
    from proteinmt.family._partition_arguments import partition_request

    with _operation(
        "family.review_family_partition",
        "family_partition",
        return_recorda,
        inputs=lambda: {"source": source if isinstance(source, str) else None},
        parameters={
            "split_supplied": development is not None,
            "check_sequences": sequences is not None,
        },
        omit=("inventory",),
    ) as run:
        annotations, development, evaluation, sequences = partition_request(
            annotations, source, development, evaluation, sequences
        )
        nx = family_graphs()
        graph = nx.Graph()
        for key, families in annotations.items():
            for family in families:
                graph.add_edge(("protein", key), ("family", family))
        blocks = tuple(
            sorted(
                tuple(sorted(key for kind, key in component if kind == "protein"))
                for component in nx.connected_components(graph)
            )
        )
        repeated = None if sequences is None else _repeated_sequences(sequences)
        result = FamilyPartition(
            source,
            annotations,
            development,
            evaluation,
            sequences,
            blocks,
            tuple(sorted(key for key, labels in annotations.items() if not labels)),
            repeated,
        )
        if run is not None and run.captures_outputs:
            run.output(
                "partition",
                {
                    "provider": "networkx.connected_components",
                    "version": nx.__version__,
                    "proteins": len(annotations),
                    "blocks": len(blocks),
                    "development": None if development is None else len(development),
                    "evaluation": len(evaluation),
                    "unassigned": len(result.unassigned),
                    "shared_blocks": None
                    if development is None
                    else len(result.shared_blocks),
                    "shared_sequences": None
                    if result.shared_sequences is None
                    else len(result.shared_sequences),
                    "issues": result.issues,
                },
                structured=True,
            )
    return result if run is None else run.result(result)
