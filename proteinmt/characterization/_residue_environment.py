"""Inspect accessibility and spatial neighbors along regions of a loaded protein."""

from dataclasses import dataclass
from itertools import chain
from math import isclose, isfinite
from numbers import Integral

from proteinmt.characterization._environment_series import EnvironmentSeries
from proteinmt.characterization._reports import (
    ChainResidues,
    EnvironmentReport,
    ResidueEnvironment,
    SpatialNeighbor,
    SurfaceContext,
)
from proteinmt.characterization._structural_regions import (
    _frame_axis,
    get_structural_regions,
)


@dataclass(frozen=True, slots=True)
class _EnvironmentSource:
    """Temporary MolSysMT evidence for one structure, shared by all queries."""

    system: object
    structure_index: int
    chemical_state_index: int | None
    context: SurfaceContext
    evidence: dict


def _contact_threshold(value):
    if value is None:
        return None
    from proteinmt._providers import molecular_tools

    puw = molecular_tools().pyunitwizard

    length = puw.ensure_quantity(
        value, dimensionality={"[L]": 1}, to_unit="nm", standardized=False
    )
    if not puw.check(length, shape=()):
        raise ValueError("contact_threshold requires a scalar length")
    nm = puw.get_value(length, to_unit="nm")
    if not isfinite(nm) or nm < 0:
        raise ValueError("contact_threshold requires a finite nonnegative length")
    return length


def _relation(query, neighbor, region):
    """A shared DSSP class alone cannot establish a shared region."""
    if neighbor["group_type"] != "amino acid":
        return "non_amino_acid" if neighbor["group_type"] else "unresolved"
    for field, different in (
        ("molecule_index", "other_molecule"),
        ("chain_index", "other_chain"),
    ):
        if query[field] is None or neighbor[field] is None:
            return "unresolved"
        if query[field] != neighbor[field]:
            return different
    if region is None or neighbor["assignment"] == "NA":
        return "unresolved"
    if neighbor["group_index"] in region.groups:
        return "same_region"
    return "outside_region" if region.bounded else "unresolved"


def _group_pairs(molecular_system, frame, atoms, threshold, with_distances):
    """Read directed group contacts, retaining optional source atom evidence."""
    import molsysmt as msm

    options = {
        "selection": atoms,
        "selection_2": "all",
        "structure_indices": [frame.structure_index],
        "threshold": threshold,
        "pbc": False,
    }
    provider = getattr(msm.structure, "get_group_contacts", None)
    if not with_distances or provider is None:
        (pairs,) = msm.structure.get_contacts(
            molecular_system,
            **options,
            output_type="sorted pairs",
            output_indices="group",
            use_gpu=False,
        )
        for source, target in pairs:
            if source != target:
                yield source, target, {}
        return

    report = provider(molecular_system, **options)
    (item,) = report["structures"]
    puw = msm.pyunitwizard
    if (
        report["schema"] != "molsysmt.group_contacts@1"
        or not report["directed"]
        or report["pbc_requested"]
        or report["pbc"]
        or not isclose(report["threshold_nm"], puw.get_value(threshold, to_unit="nm"))
        or item["structure_index"] != frame.structure_index
        or any(len(axis) for axis in report["unassigned_atom_indices"].values())
    ):
        raise ValueError("inconsistent MolSysMT group contact context")
    pairs = item["group_pairs"]
    distances = item["minimum_distances"]
    if not puw.is_quantity(distances) or not puw.check(
        distances, dimensionality={"[L]": 1}, shape=(len(pairs),)
    ):
        raise ValueError("expected one minimum distance per contacting group pair")
    for (source, target), distance, atom_pair, count in zip(
        pairs, distances, item["minimum_atom_pairs"], item["counts"], strict=True
    ):
        value = puw.get_value(distance, to_unit="nm")
        if (
            source == target
            or not isinstance(count, Integral)
            or count < 1
            or not isfinite(value)
            or value < 0
            or not all(isinstance(index, Integral) for index in atom_pair)
        ):
            raise ValueError("invalid MolSysMT group contact evidence")
        yield (
            source,
            target,
            {
                "minimum_distance": distance,
                "minimum_atom_pair": tuple(map(int, atom_pair)),
                "atom_contact_count": int(count),
            },
        )


def _neighbors(
    molecular_system, frame, groups, threshold, evidence, info, regions, with_distances
):
    """Keep each full residue as a query against all atoms of the loaded system."""
    if threshold is None or not groups:
        return {}

    atoms = list(chain.from_iterable(evidence[g]["atom_indices"] for g in groups))
    pairs = _group_pairs(molecular_system, frame, atoms, threshold, with_distances)
    by_query = {g: [] for g in groups}
    for source, target, detail in pairs:
        if source not in by_query or target not in info:
            raise ValueError("inconsistent MolSysMT contact group axes")
        if detail:
            a, b = detail["minimum_atom_pair"]
            if (
                a not in evidence[source]["atom_indices"]
                or b not in evidence[target]["atom_indices"]
            ):
                raise ValueError("inconsistent MolSysMT minimum atom pair")
        relation = _relation(info[source], info[target], regions.get(source))
        by_query[source].append(
            SpatialNeighbor(**info[target], relation=relation, **detail)
        )
    return {g: tuple(neighbors) for g, neighbors in by_query.items()}


def _areas(molecular_system, frame, groups, context):
    """Request whole-group areas while keeping the entire occluding system."""
    if not groups:
        return {}

    import molsysmt as msm

    puw = msm.pyunitwizard
    areas = msm.physchem.get_sasa(
        molecular_system,
        element="group",
        selection=groups,
        structure_indices=[frame.structure_index],
        engine=context.engine,
        pbc=context.pbc,
        probe_radius=context.probe_radius,
        n_sphere_points=context.n_sphere_points,
    )
    if not puw.is_quantity(areas) or not puw.check(
        areas, dimensionality={"[L]": 2}, shape=(1, len(groups))
    ):
        raise ValueError("expected one area quantity per output group in one frame")
    values = puw.get_value(areas, to_unit="nm**2")[0]
    if any(not isfinite(v) or v < 0 for v in values):
        raise ValueError("expected finite nonnegative SASA")
    return dict(zip(groups, areas[0], strict=True))


def _surface_context(molecular_system, structure_index, coverage):
    """Require coordinates for every occluder, including unrequested groups."""
    import molsysmt as msm

    readiness = coverage["chemical_readiness"]
    if readiness["fields"]["coordinates"]["status"] != "present":
        raise ValueError(
            f"all occluding atoms need finite coordinates in structure {structure_index}"
        )
    system = msm.get(
        molecular_system,
        n_atoms=True,
        n_waters=True,
        reference_chemical_state_index=True,
        box=True,
        structure_indices=[structure_index],
        get_missing_bonds=False,
        output_type="dictionary",
    )
    if len(readiness["atom_indices"]) != system["n_atoms"]:
        raise ValueError("incomplete coverage of the occluding system")
    return SurfaceContext(
        n_atoms=system["n_atoms"],
        n_waters=system["n_waters"],
        n_explicit_hydrogens=len(readiness["explicit_hydrogen_atom_indices"]),
        has_box=system["box"] is not None,
        reference_chemical_state_index=system["reference_chemical_state_index"],
        groups_with_missing_heavy_atoms=tuple(
            item["group_index"]
            for item in coverage["groups"]
            if item["heavy_atoms"]["missing_atom_names"]
        ),
    )


def _group_info(molecular_system, frame, groups, evidence):
    """Use the same MolSysMT group identifiers for queries and their neighbors."""
    import molsysmt as msm

    axes = msm.get(
        molecular_system,
        element="group",
        selection=groups,
        group_index=True,
        group_type=True,
        molecule_type=True,
        molecule_index=True,
        chain_index=True,
        chain_id=True,
        get_missing_bonds=False,
        output_type="dictionary",
        structure_indices=[frame.structure_index],
        chemical_state="structure",
    )
    if list(axes["group_index"]) != groups or set(groups).difference(evidence):
        raise ValueError("inconsistent MolSysMT residue axes")

    info = {}
    for i, g in enumerate(groups):
        item = evidence[g]
        heavy = item["heavy_atoms"]
        missing = heavy["missing_atom_names"]
        info[g] = {
            "group_index": g,
            "group_id": item["group_id"],
            "group_name": item["group_name"],
            "group_type": axes["group_type"][i],
            "molecule_index": axes["molecule_index"][i],
            "molecule_type": axes["molecule_type"][i],
            "chain_index": axes["chain_index"][i],
            "chain_id": axes["chain_id"][i],
            "assignment": frame.assignments[g],
            "heavy_atom_status": heavy["status"],
            "missing_heavy_atoms": None if missing is None else tuple(missing),
            "coverage_reasons": tuple(item["reason_codes"]),
        }
    return info


def _prepare_environment(molecular_system, structure_index, *, reuse=None):
    """Check the complete coordinate context before any geometric measurement."""
    from proteinmt._providers import molecular_tools

    msm = molecular_tools()

    if isinstance(structure_index, bool) or not isinstance(structure_index, Integral):
        raise TypeError("supply one integer structure index")
    structure_index = int(structure_index)
    if (
        reuse is not None
        and reuse.system is molecular_system
        and reuse.structure_index == structure_index
    ):
        return reuse
    coverage = msm.build.get_residue_chemical_coverage(
        molecular_system,
        structure_indices=[structure_index],
        chemical_state="structure",
    )
    readiness = coverage["chemical_readiness"]
    return _EnvironmentSource(
        molecular_system,
        readiness["structure_index"],
        readiness["chemical_state_index"],
        _surface_context(molecular_system, structure_index, coverage),
        {row["group_index"]: row for row in coverage["groups"]},
    )


def _chain_residues(info):
    """Keep a shared partner population for each chain and molecular copy."""
    chains = {}
    for g, item in info.items():
        key = item["molecule_index"], item["chain_index"]
        if item["group_type"] == "amino acid" and None not in key:
            assessed, excluded = chains.setdefault(key, (set(), set()))
            if item["heavy_atom_status"] == "assessed":
                assessed.add(g)
            else:
                excluded.add(g)
    return {
        key: ChainResidues(frozenset(assessed), frozenset(excluded))
        for key, (assessed, excluded) in chains.items()
    }


def _environment_rows(source, frame, requested, threshold, *, with_distances=False):
    """Measure the requested groups in their full structural context."""
    if (
        source.structure_index != frame.structure_index
        or source.chemical_state_index != frame.chemical_state_index
    ):
        raise ValueError("inconsistent frame or chemical state for residue coverage")
    groups = sorted(set(requested))
    if not groups:
        return {}
    molecular_system = source.system
    context = source.context
    evidence = source.evidence
    regions = {g: region for region in frame.regions for g in region.groups}
    issues = {p.group_index: p.issue for p in frame.requested_positions}
    population = groups if threshold is None else list(range(len(frame.assignments)))
    info = _group_info(molecular_system, frame, population, evidence)
    excluded = {}
    for g in groups:
        if info[g]["group_type"] != "amino acid":
            excluded[g] = "not_amino_acid"
        elif info[g]["molecule_type"] != frame.molecule_type:
            excluded[g] = "outside_molecule_type"
        elif len(evidence[g]["atom_indices"]) == 0:
            excluded[g] = "no_atoms"
        elif frame.chemical_state_index != context.reference_chemical_state_index:
            excluded[g] = "non_reference_state"
    eligible = [g for g in groups if g not in excluded]
    areas = _areas(molecular_system, frame, eligible, context)
    neighbors = _neighbors(
        molecular_system,
        frame,
        eligible,
        threshold,
        evidence,
        info,
        regions,
        with_distances,
    )
    chains = _chain_residues(info) if neighbors else {}
    rows = {}
    for g in groups:
        key = info[g]["molecule_index"], info[g]["chain_index"]
        rows[g] = ResidueEnvironment(
            **info[g],
            region=regions.get(g),
            region_issue=issues.get(g),
            sasa=areas.get(g),
            sasa_issue=excluded.get(g),
            neighbors=neighbors.get(g),
            contact_issue="not_requested" if threshold is None else excluded.get(g),
            chain_residues=chains.get(key) if g in neighbors else None,
        )
    return rows


def get_residue_environment(
    molecular_system,
    *,
    selection=None,
    structure_index=None,
    structure_indices=None,
    syntax="MolSysMT",
    molecule_type="protein",
    paths=None,
    contact_threshold=None,
) -> EnvironmentReport | EnvironmentSeries:
    """Inspect residues in one structure or across a loaded series.

    Default to structure 0. Supply structure_indices for a series, even for
    one index. Keep repetitions for inspection and count distinct indices
    once per chemical state in each residue profile.

    Default to amino acids of the requested molecule type. An explicit selection
    retains every group and repetition, including out-of-scope positions. Each
    profile uses the path order of the corresponding frame.regions entry.
    Areas keep the units returned by MolSysMT under the current unit policy.
    Its MDTraj SASA route uses the reference topology and ignores the box
    with pbc=False. Withhold areas and contacts for a different state.

    Supply a length such as "4 angstroms" for contacts on the same Cartesian
    coordinates. MolSysMT tests all supplied atoms against each complete query
    residue and projects inclusive contacts onto distinct group pairs. Exclude
    the query group itself. An empty tuple means no other group was observed
    within the threshold. None means the neighborhood was not evaluated.
    """
    from ._arguments import frame_request

    structure_index, structure_indices = frame_request(
        molecule_type, structure_index, structure_indices
    )
    if selection is None:
        selection = f"molecule_type=='{molecule_type}' and group_type=='amino acid'"
        syntax = "MolSysMT"

    threshold = _contact_threshold(contact_threshold)
    if paths is not None:
        paths = tuple(paths)

    def observe(index):
        return _single_environment(
            molecular_system, index, selection, syntax, molecule_type, paths, threshold
        )

    if structure_indices is None:
        return observe(structure_index)
    order, _ = _frame_axis(molecular_system, structure_indices)
    reports = {index: observe(index) for index in dict.fromkeys(order)}
    return EnvironmentSeries(tuple(reports[index] for index in order), threshold)


def _single_environment(
    molecular_system,
    structure_index,
    selection,
    syntax,
    molecule_type,
    paths,
    threshold,
):
    source = _prepare_environment(molecular_system, structure_index)
    frame = get_structural_regions(
        molecular_system,
        selection=selection,
        structure_index=structure_index,
        syntax=syntax,
        molecule_type=molecule_type,
        paths=paths,
    )
    requested = tuple(p.group_index for p in frame.requested_positions)
    profile_groups = {g for region in frame.regions for g in region.groups}
    rows = _environment_rows(source, frame, profile_groups.union(requested), threshold)
    return EnvironmentReport(
        frame,
        source.context,
        tuple(rows[g] for g in requested),
        tuple(tuple(rows[g] for g in region.groups) for region in frame.regions),
        threshold,
    )
