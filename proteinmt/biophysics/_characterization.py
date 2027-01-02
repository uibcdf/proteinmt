"""Read existing molecular, family and experimental evidence on a common reference."""

from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field
from numbers import Integral
from types import MappingProxyType

from proteinmt._display import _summary
from proteinmt._recording import _operation
from proteinmt._sequence import _check_position, _check_sequence_interval
from proteinmt.biophysics._exposure import (
    ExposureReading,
    ExposureReview,
    ExposureScope,
    review_exposure,
)
from proteinmt.biophysics._folding_review import FoldingPosition, FoldingReview
from proteinmt.biophysics._positions import CopyPosition, _copy_position
from proteinmt.biophysics._property_series import PropertySeries
from proteinmt.family import (
    ConservationComparison,
    DepositedPosition,
    DepositReview,
    DomainArchitecture,
    DomainAssessment,
    DomainCoverage,
    FamilyEnvironment,
    FamilyPosition,
    PositionChange,
)
from proteinmt.variant import ProteinForm, _require_text


@dataclass(frozen=True, slots=True)
class ProteinPosition:
    """One source position shared by all copies, including unselected positions."""

    index: int
    symbol: str
    placements: tuple[CopyPosition, ...]
    conservation: FamilyPosition | None
    comparison: PositionChange | None
    domains: tuple[DomainAssessment, ...]
    folding: FoldingPosition | None
    deposits: tuple[DepositedPosition | None, ...] | None

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            position=self.index,
            symbol=self.symbol,
            copies=len(self.placements),
            domains=len(self.domains),
            column=self.conservation.column_index if self.conservation else None,
            frequency=self.conservation.reference_frequency
            if self.conservation
            else None,
        )


@dataclass(frozen=True, slots=True)
class ProteinResidue:
    """A loaded residue in a particular frame and its supported source position."""

    exposure: ExposureReading
    position: ProteinPosition | None

    @property
    def group_index(self) -> int:
        return self.exposure.group_index

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            group=self.group_index,
            structure=self.exposure.structure_index,
            selected=self.exposure.selected,
            position=self.position.index if self.position else None,
            relative=self.exposure.relative,
        )


@dataclass(frozen=True, slots=True)
class ProteinScope:
    """One frame, selected chain or complete structural region in path order."""

    exposure: ExposureScope
    rows: tuple[ProteinResidue, ...]

    def for_group(self, group_index: int) -> ProteinResidue:
        reading = self.exposure.for_group(group_index)
        return next(row for row in self.rows if row.exposure is reading)

    def for_chain(self, chain_index: int) -> "ProteinScope":
        scope = self.exposure.for_chain(chain_index)
        return ProteinScope(
            scope,
            tuple(
                r for r in self.rows if r.exposure.residue.chain_index == chain_index
            ),
        )

    def for_position(self, position: int) -> tuple[ProteinResidue, ...]:
        """Return all identical groups at a reference position within this scope."""
        if isinstance(position, bool) or not isinstance(position, Integral):
            raise TypeError("expected an integer reference position")
        if position < 0:
            raise ValueError("negative reference position")
        return tuple(
            row for row in self.rows if row.exposure.reference_position == position
        )

    @property
    def selected(self) -> tuple[ProteinResidue, ...]:
        return tuple(row for row in self.rows if row.exposure.selected)

    @property
    def positions(self) -> tuple[ProteinPosition, ...]:
        """Distinct supported positions in first encounter order across copies."""
        return tuple(
            {
                r.position.index: r.position
                for r in self.rows
                if r.position is not None
            }.values()
        )

    @property
    def unmapped_groups(self) -> tuple[int, ...]:
        return tuple(r.group_index for r in self.rows if r.position is None)

    @property
    def family_positions(self) -> tuple[int, ...]:
        """Positions with a reference frequency in the requested counting unit."""
        return tuple(
            p.index
            for p in self.positions
            if p.conservation is not None
            and p.conservation.reference_frequency is not None
        )

    @property
    def domain_positions(self) -> dict[str, tuple[int, ...]]:
        """One list per supported match. Overlapping annotations retain their own identities."""
        by_match = defaultdict(list)
        for position in self.positions:
            for match in position.domains:
                by_match[match.match.match_id].append(position.index)
        return {key: tuple(values) for key, values in by_match.items()}

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            structure=self.exposure.structure_index,
            groups=len(self.rows),
            positions=len(self.positions),
            unmapped=len(self.unmapped_groups),
            family_positions=len(self.family_positions),
            domains=len(self.domain_positions),
        )


@dataclass(frozen=True, slots=True)
class ProteinDomain:
    """One annotation across its source, the full reference and the selected copies."""

    assessment: DomainAssessment
    positions: tuple[ProteinPosition, ...] | None
    copies: tuple[DomainCoverage, ...]
    frames: tuple[ProteinScope, ...]

    def for_chain(self, chain_index: int) -> DomainCoverage:
        if isinstance(chain_index, bool) or not isinstance(chain_index, Integral):
            raise TypeError("expected an integer chain index")
        for copy in self.copies:
            if copy.placement.chain.chain_index == chain_index:
                return copy
        raise ValueError("chain outside the projection")

    def for_structure(self, structure_index: int) -> ProteinScope:
        """Selected identical pairs only. Read assessment.status for unresolved matches."""
        from proteinmt.characterization._region_series import _structure_offset

        indices = tuple(frame.exposure.structure_index for frame in self.frames)
        return self.frames[_structure_offset(indices, structure_index)]

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            match=self.assessment.match.match_id,
            status=self.assessment.status,
            positions=None if self.positions is None else len(self.positions),
            represented=tuple(c.represented_count for c in self.copies),
        )


@dataclass(frozen=True, slots=True)
class ProteinCharacterization:
    """Reference evidence, molecular observations and whole-form measurements."""

    form: ProteinForm
    environment: FamilyEnvironment
    exposure: ExposureReview
    domains: tuple[DomainArchitecture, ...]
    comparison: ConservationComparison | None
    deposit: DepositReview | None
    folding: FoldingReview | None
    properties: PropertySeries | None
    positions: tuple[ProteinPosition, ...]
    frames: tuple[ProteinScope, ...]
    _matches: Mapping[str, DomainAssessment] = field(repr=False)

    def for_position(self, position: int) -> ProteinPosition:
        _check_position(position, self.positions)
        return self.positions[position]

    def residues_for_position(
        self, position: int, *, structure_index: int
    ) -> tuple[ProteinResidue, ...]:
        """Read selected copies on one frame, checking the full reference bounds."""
        self.for_position(position)
        return self.for_structure(structure_index).for_position(position)

    def interval(self, start: int, stop: int) -> tuple[ProteinPosition, ...]:
        """Read a half-open interval on the full reference, including gaps."""
        _check_sequence_interval(self.positions, start, stop)
        return self.positions[start:stop]

    def for_structure(self, structure_index: int) -> ProteinScope:
        from proteinmt.characterization._region_series import _structure_offset

        return self.frames[
            _structure_offset(
                self.exposure.structure.structure_indices, structure_index
            )
        ]

    def for_group(
        self, group_index: int, *, structure_index: int | None = None
    ) -> ProteinResidue:
        """Use the selected group on one original loaded frame."""
        if structure_index is None:
            if len(self.frames) != 1:
                raise ValueError("choose one structure_index")
            return self.frames[0].for_group(group_index)
        return self.for_structure(structure_index).for_group(group_index)

    def region_for_group(
        self, group_index: int, *, structure_index: int | None = None
    ) -> ProteinScope:
        """Read all groups in the supported run, including context outside the selection."""
        scope = self.exposure.region_for_group(
            group_index, structure_index=structure_index
        )
        return _scope(scope, self.positions)

    def for_domain(self, match_id: str) -> ProteinDomain:
        """Retain unresolved annotations and distinguish representation from selection."""
        _require_text("match_id", match_id)
        if match_id not in self._matches:
            raise ValueError("unknown domain match ID")
        assessment = self._matches[match_id]
        covered = assessment.covered_positions
        positions = (
            None if covered is None else tuple(self.positions[i] for i in covered)
        )
        copies = tuple(
            DomainCoverage(assessment, p) for p in self.environment.placements
        )
        return ProteinDomain(
            assessment, positions, copies, self._frames_for_positions(covered)
        )

    def _frames_for_positions(self, covered):
        """Restrict each frame to the selected identical groups in a source interval."""
        indices = set(covered or ())
        frames = []
        for frame in self.frames:
            rows = tuple(
                r
                for r in frame.rows
                if r.position is not None and r.position.index in indices
            )
            scope = ExposureScope(
                frame.exposure.structure_index,
                frame.exposure.chemical_state_index,
                tuple(r.exposure for r in rows),
            )
            frames.append(ProteinScope(scope, rows))
        return tuple(frames)

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            form=self.form.form_id,
            positions=len(self.positions),
            copies=len(self.environment.placements),
            frames=len(self.frames),
            domains=len(self._matches),
            family=self.environment.family is not None,
            assays=len(self.properties.rows) if self.properties else None,
        )


def _scope(exposure, positions):
    return ProteinScope(
        exposure,
        tuple(
            ProteinResidue(
                r,
                positions[r.reference_position]
                if r.reference_position is not None
                else None,
            )
            for r in exposure.rows
        ),
    )


def _positions(environment, matches, comparison, deposit, folding):
    by_position = defaultdict(list)
    for assessment in matches.values():
        for index in assessment.covered_positions or ():
            by_position[index].append(assessment)
    selected = {site.group_index: site for site in environment.rows}
    sequence = environment.reference_sequence
    for index, symbol in enumerate(sequence):
        conservation = environment.conservation_at(index)
        placements = tuple(
            _copy_position(copy, sequence, index, selected)
            for copy in environment.placements
        )
        point = (
            folding._position(index, placements, conservation)
            if folding is not None
            else None
        )
        change = None
        if comparison is not None and conservation.family_position is not None:
            change = comparison.for_position(conservation.family_position)
        yield ProteinPosition(
            index,
            symbol,
            placements,
            conservation,
            change,
            tuple(by_position[index]),
            point,
            deposit.for_position(index) if deposit is not None else None,
        )


def characterize_protein(
    environment: FamilyEnvironment,
    *,
    form: ProteinForm,
    domains: Iterable[DomainArchitecture] = (),
    comparison: ConservationComparison | None = None,
    exposure: ExposureReview | None = None,
    deposit: DepositReview | None = None,
    folding: FoldingReview | None = None,
    properties: PropertySeries | None = None,
    return_recorda: bool = False,
) -> ProteinCharacterization | tuple[ProteinCharacterization, object]:
    """Connect supplied protein evidence to an existing molecular projection.

    Use the complete reference form and the same projection for all molecular
    reports. Unpaired groups retain their local environment. A whole-form
    assay remains on the characterization. A domain can cover several copies
    without duplicating a source position or a family sample.
    """
    from proteinmt.biophysics._characterization_arguments import (
        characterization_request,
    )

    with _operation(
        "biophysics.characterize_protein",
        "protein_characterization",
        return_recorda,
        inputs=lambda: {
            "form": form.form_id if isinstance(form, ProteinForm) else None,
            "deposit_source": deposit.source
            if isinstance(deposit, DepositReview)
            else None,
            "family_reference": environment.family.reference
            if isinstance(environment, FamilyEnvironment)
            and environment.family is not None
            else None,
            "scale_source": exposure.source
            if isinstance(exposure, ExposureReview)
            else None,
        },
        parameters={"reference_origin": 0},
        omit=(
            "environment",
            "domains",
            "comparison",
            "exposure",
            "deposit",
            "folding",
            "properties",
        ),
    ) as run:
        domains, exposure = characterization_request(
            environment,
            form,
            domains,
            comparison,
            exposure,
            deposit,
            folding,
            properties,
        )
        if exposure is None:
            exposure = review_exposure(environment)
        matches = {
            a.match.match_id: a for report in domains for a in report.assessments
        }
        positions = tuple(
            _positions(environment, matches, comparison, deposit, folding)
        )
        frames = tuple(_scope(frame, positions) for frame in exposure.frames)
        result = ProteinCharacterization(
            form,
            environment,
            exposure,
            domains,
            comparison,
            deposit,
            folding,
            properties,
            positions,
            frames,
            MappingProxyType(matches),
        )
        if run is not None and run.captures_outputs:
            run.output(
                "characterization",
                {
                    "positions": len(positions),
                    "family_start": environment.family_start,
                    "family_unit": environment.family.count_by
                    if environment.family
                    else None,
                    "deposit": deposit is not None,
                    "domain_matches": len(matches),
                    "exposure_areas": sum(len(f.exposure.measured) for f in frames),
                    "copies": len(environment.placements),
                    "structures": len(frames),
                    "structure_indices": exposure.structure.structure_indices
                    if len(frames) <= 128
                    else None,
                    "groups": sum(len(f.rows) for f in frames),
                    "unmapped": sum(len(f.unmapped_groups) for f in frames),
                    "family_positions": sum(
                        p.conservation is not None
                        and p.conservation.reference_frequency is not None
                        for p in positions
                    ),
                    "domains": dict(Counter(a.status for a in matches.values())),
                    "domain_positions": sum(bool(p.domains) for p in positions),
                    "compared": sum(p.comparison is not None for p in positions),
                    "protection_records": len(folding.protection)
                    if folding is not None
                    else None,
                    "assays": len(properties.rows) if properties is not None else None,
                    "observed_only": exposure.observed_only,
                },
                structured=True,
            )
    return result if run is None else run.result(result)
