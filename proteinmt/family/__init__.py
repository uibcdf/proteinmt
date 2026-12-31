"""Summarize supplied alignments and place their evidence on molecular copies."""

from proteinmt.family._coordinates import (
    CoordinateChange,
    CoordinateCoverage,
    CoordinatePosition,
    CoordinateRecord,
    CoordinateReview,
    CoordinateRevision,
    compare_coordinate_evidence,
    review_coordinate_evidence,
)
from proteinmt.family._deposit import (
    DepositedChain,
    DepositedPosition,
    DepositReview,
    review_deposited_sequence,
)
from proteinmt.family._domains import (
    DomainArchitecture,
    DomainAssessment,
    DomainCoverage,
    DomainMatch,
    DomainWitness,
    assess_domain_architecture,
)
from proteinmt.family._family_comparison import (
    ConservationComparison,
    PositionChange,
    PositionEstimate,
    SamplingWeights,
    compare_conservation_profiles,
    review_family_sampling,
)
from proteinmt.family._family_environment import (
    ChainPlacement,
    FamilyEnvironment,
    FamilyPosition,
    FamilySite,
    project_family_environment,
)
from proteinmt.family._family_profile import (
    AlignedRow,
    Column,
    ConservationProfile,
    SampleIssue,
    get_conservation_profile,
)
from proteinmt.family._partition import FamilyPartition, review_family_partition

__all__ = [
    "AlignedRow",
    "ChainPlacement",
    "Column",
    "ConservationComparison",
    "ConservationProfile",
    "CoordinateChange",
    "CoordinateCoverage",
    "CoordinatePosition",
    "CoordinateRecord",
    "CoordinateReview",
    "CoordinateRevision",
    "DepositReview",
    "DepositedChain",
    "DepositedPosition",
    "DomainArchitecture",
    "DomainAssessment",
    "DomainCoverage",
    "DomainMatch",
    "DomainWitness",
    "FamilyEnvironment",
    "FamilyPartition",
    "FamilyPosition",
    "FamilySite",
    "PositionChange",
    "PositionEstimate",
    "SampleIssue",
    "SamplingWeights",
    "assess_domain_architecture",
    "compare_conservation_profiles",
    "compare_coordinate_evidence",
    "get_conservation_profile",
    "project_family_environment",
    "review_deposited_sequence",
    "review_coordinate_evidence",
    "review_family_partition",
    "review_family_sampling",
]
