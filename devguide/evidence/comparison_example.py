"""Compare two stored forms, an incomplete input and two molecular copies."""

from devguide.evidence.region_example import (
    load_1tcd,
    load_181l,
    load_capped_model,
    load_partial_181l,
)
from proteinmt.characterization import compare_structural_regions


def _describe(region):
    return f"{region.assignment} {region.groups}"


def _show(comparison, group):
    match = comparison.for_group(group)
    references = ", ".join(map(_describe, match.references))
    print(f"{_describe(match.query)} -> {references or 'unknown'}  {match.status}")
    if match.differences:
        print("  Differences", *match.differences)
    if match.issues:
        print("  Evidence limits", *match.issues)


def main():
    free = load_181l()
    forms = compare_structural_regions(free, load_capped_model())
    print("181L and the capped model", forms.counts)
    for path in (forms.query_chain, forms.reference_chain):
        print("  Ends", path.left.reason, path.right.reason)
    _show(forms, 4)

    partial = compare_structural_regions(free, load_partial_181l())
    print("181L against the PDB with incomplete connectivity", partial.counts)
    _show(partial, 4)
    print(" ", partial.reference_chain.reason)

    molsys, _ = load_1tcd()
    copies = compare_structural_regions(
        molsys, molsys, chain_index=0, reference_chain_index=1
    )
    print("1TCD copies", copies.counts)
    for group in (4, 77, 204, 0):
        _show(copies, group)


if __name__ == "__main__":
    main()
