"""Follow supplied position scores through existing maps of molecular copies."""

from collections import Counter
from collections.abc import Iterable, Mapping, Set
from dataclasses import dataclass, field
from types import MappingProxyType

from proteinmt._display import _summary
from proteinmt._recording import _operation
from proteinmt._sequence import _check_position
from proteinmt.biophysics._position_profile import ProfileReview
from proteinmt.biophysics._positions import CopyPosition, _copy_position
from proteinmt.biophysics._profile_comparison import (
    ProfileComparison,
    ProfileCoverage,
    ProfileSupport,
    _coverage,
)
from proteinmt.characterization import RegionEnvironment
from proteinmt.family._family_environment import (
    ChainPlacement,
    FamilyEnvironment,
    FamilySite,
    _check_chain_axis,
)


@dataclass(frozen=True, slots=True)
class ProfileCopy:
    """Complete source axis for one copy, including gaps and unselected matches."""

    placement: ChainPlacement
    positions: tuple[CopyPosition, ...]
    coverage: ProfileCoverage
    selected_coverage: ProfileCoverage

    def for_position(self, position: int) -> CopyPosition:
        _check_position(position, self.positions)
        return self.positions[position]

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            chain=self.placement.chain.chain_index,
            positions=len(self.positions),
            identical=len(self.coverage.positions),
            selected_identical=len(self.selected_coverage.positions),
            issue=self.placement.issue,
        )


@dataclass(frozen=True, slots=True)
class ProfileGroup:
    """One selected group. Only an identical match admits a source profile."""

    site: FamilySite
    support: ProfileSupport | None

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            group=self.site.group_index,
            status=self.site.status,
            position=self.site.reference_position,
            placed=self.support is not None,
        )


@dataclass(frozen=True, slots=True)
class ProfileRegion:
    """Full structural extent and its selected subset in one distinct frame."""

    environment: RegionEnvironment
    support: tuple[ProfileSupport | None, ...]
    coverage: ProfileCoverage
    selected_coverage: ProfileCoverage

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            structure=self.environment.structure_index,
            groups=len(self.support),
            identical=len(self.coverage.positions),
            selected_identical=len(self.selected_coverage.positions),
            issue=self.environment.issue,
        )


def _summarize(source, rows):
    labelled = isinstance(source, ProfileComparison)
    return _coverage(rows, len(source.rows) if labelled else 1, labelled)


@dataclass(frozen=True, slots=True)
class ProfileProjection:
    """Read one score review or comparison on the copies of an existing projection."""

    source: ProfileReview | ProfileComparison
    environment: FamilyEnvironment
    positions: tuple[ProfileSupport, ...]
    copies: tuple[ProfileCopy, ...]
    rows: tuple[ProfileGroup, ...]
    selected_coverage: ProfileCoverage
    _matches: Mapping[int, ProfileSupport] = field(repr=False)

    def for_position(self, position: int) -> ProfileSupport:
        """Original sequence evidence regardless of map or selection."""
        _check_position(position, self.positions)
        return self.positions[position]

    def coverage_for_positions(self, positions: Iterable[int]) -> ProfileCoverage:
        """Count distinct original positions in the provided order."""
        if isinstance(positions, (str, bytes, Mapping, Set)):
            raise TypeError("expected ordered reference positions")
        return _summarize(self.source, (self.for_position(i) for i in positions))

    def for_group(self, group_index: int) -> ProfileGroup:
        """Look up one group in the union of all frame selections."""
        site = self.environment.for_group(group_index)
        return next(row for row in self.rows if row.site is site)

    def for_structure(self, structure_index: int) -> tuple[ProfileGroup, ...]:
        """Preserve order and repetitions of the original selection in this frame."""
        selected = self.environment.for_structure(structure_index)
        by_group = {row.site.group_index: row for row in self.rows}
        return tuple(by_group[site.group_index] for site in selected)

    def region_for_group(
        self, group_index: int, *, structure_index: int | None = None
    ) -> ProfileRegion:
        """Use the complete existing chain map, even outside this frame's selection."""
        view = self.environment.series.region_for_group(
            group_index, structure_index=structure_index
        )
        return self._region(view)

    def _region(self, view):
        rows = tuple(self._matches.get(r.group_index) for r in view.rows)
        selected = () if view.region is None else view.region.overlap
        return ProfileRegion(
            view,
            rows,
            _summarize(self.source, rows),
            _summarize(self.source, (self._matches.get(i) for i in selected)),
        )

    def regions_for_group(self, group_index: int) -> tuple[ProfileRegion | None, ...]:
        """One entry per distinct structure in request order. None means unselected."""
        self.environment.for_group(group_index)
        views = {}
        for report in self.environment.series.frames:
            index = report.frame.structure_index
            if index in views:
                continue
            views[index] = (
                self._region(report.region_for_group(group_index))
                if any(r.group_index == group_index for r in report.rows)
                else None
            )
        return tuple(views.values())

    @property
    def structure_indices(self) -> tuple[int, ...]:
        return tuple(dict.fromkeys(self.environment.series.structure_indices))

    def _repr_pretty_(self, printer, cycle):
        _summary(
            printer,
            self,
            positions=len(self.positions),
            copies=len(self.copies),
            selected_groups=len(self.rows),
            selected_positions=len(self.selected_coverage.positions),
            structures=len(self.structure_indices),
        )


def _project(source, environment):
    sequence = environment.reference_sequence
    if isinstance(source, ProfileReview):
        support = tuple(
            ProfileSupport(row.position, None, (row,), None) for row in source.rows
        )
    else:
        support = tuple(source.for_position(i) for i in range(len(sequence)))
    selected = {site.group_index: site for site in environment.rows}
    copies, matches = [], {}
    for placement in environment.placements:
        _check_chain_axis(placement, sequence)
        positions = tuple(
            _copy_position(placement, sequence, i, selected)
            for i in range(len(sequence))
        )
        complete, displayed = [], []
        for i, pair in enumerate(positions):
            if pair.status != "identical":
                continue
            if pair.group_index in matches:
                raise ValueError("group assigned to multiple copies")
            matches[pair.group_index] = support[i]
            complete.append(support[i])
            if pair.site is not None:
                displayed.append(support[i])
        copies.append(
            ProfileCopy(
                placement,
                positions,
                _summarize(source, complete),
                _summarize(source, displayed),
            )
        )
    rows = []
    for site in environment.rows:
        match = matches.get(site.group_index)
        if (site.status == "identical") != (match is not None) or (
            match is not None and match.position != site.reference_position
        ):
            raise ValueError("selected site differs from the complete chain map")
        rows.append(ProfileGroup(site, match))
    return ProfileProjection(
        source,
        environment,
        support,
        tuple(copies),
        tuple(rows),
        _summarize(source, (row.support for row in rows)),
        MappingProxyType(matches),
    )


def project_position_profiles(
    environment: FamilyEnvironment,
    source: ProfileReview | ProfileComparison,
    *,
    return_recorda: bool = False,
) -> ProfileProjection | tuple[ProfileProjection, object]:
    """Place saved scores and optional labels on a previously mapped protein.

    Use an environment on the same complete sequence. The mapping describes
    structural context only. It cannot verify the assay specimen or turn
    copies, repeated selections or structures into independent observations.
    """
    from proteinmt.biophysics._profile_arguments import projection_request

    def inputs():
        if isinstance(source, ProfileReview):
            return {"method": source.profile.method}
        if isinstance(source, ProfileComparison):
            return {
                "form": source.reference.reference.form_id,
                "source": source.reference.source,
                **(
                    {
                        f"method_{i}": row.review.profile.method
                        for i, row in enumerate(source.rows)
                    }
                    if len(source.rows) <= 32
                    else {"methods_omitted": True}
                ),
            }
        return {}

    with _operation(
        "biophysics.project_position_profiles",
        "profile_projection",
        return_recorda,
        inputs=inputs,
        parameters={"placement": "identical", "position_origin": 0},
        omit=("molecular_context",),
    ) as run:
        projection_request(environment, source)
        result = _project(source, environment)
        if run is not None and run.captures_outputs:
            scope = result.selected_coverage
            run.output(
                "projection",
                {
                    "positions": len(result.positions),
                    "copies": len(result.copies),
                    "groups": len(result.rows),
                    "selected_groups": [r.site.group_index for r in result.rows]
                    if len(result.rows) <= 128
                    else None,
                    "structure_count": len(result.structure_indices),
                    "structure_indices": result.structure_indices
                    if len(result.structure_indices) <= 128
                    else None,
                    "status": dict(Counter(r.site.status for r in result.rows)),
                    "selected_positions": len(scope.positions),
                    "scored": scope.scored if len(scope.scored) <= 32 else None,
                    "labelled": scope.labelled,
                    "shared": None
                    if scope.shared_positions is None
                    else len(scope.shared_positions),
                },
                structured=True,
            )
    return result if run is None else run.result(result)
