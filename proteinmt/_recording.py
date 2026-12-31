"""Borrow an optional Recorda session at a public scientific decision."""

import sys
from contextlib import nullcontext


def _source_inputs(*groups):
    """Keep source IDs in input policy scope without reading an iterator twice."""
    if (
        any(type(rows) not in (list, tuple) for _, rows, _ in groups)
        or sum(len(rows) for _, rows, _ in groups) > 32
    ):
        return {"sources_omitted": True}
    return {
        f"{label}_source_{index}": row.source
        for label, rows, expected in groups
        for index, row in enumerate(rows)
        if isinstance(row, expected)
    }


def _operation(
    name, profile, return_recorda, *, inputs, parameters, omit=(), revision=1
):
    if type(return_recorda) is not bool:
        raise TypeError("return_recorda must be a bool")
    provider = sys.modules.get("recorda")
    if return_recorda:
        from proteinmt._providers import recording

        provider = recording()
    call = getattr(provider, "call", None)
    if not callable(call):
        return nullcontext()
    return call(
        "proteinmt." + name,
        profile=profile,
        return_recorda=return_recorda,
        inputs={**inputs(), **{key: provider.Omitted() for key in omit}},
        parameters=parameters,
        implementation={"package": "proteinmt", "method": f"{profile}@{revision}"},
    )
