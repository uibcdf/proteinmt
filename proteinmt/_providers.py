"""Resolve optional providers at the point of use and preserve import errors."""

from depdigest import dep_digest


@dep_digest("networkx")
def family_graphs():
    import networkx

    return networkx


@dep_digest("molsysmt")
def molecular_tools():
    import molsysmt

    return molsysmt


@dep_digest("pyunitwizard")
def quantities():
    import pyunitwizard

    return pyunitwizard


@dep_digest("recorda")
def recording():
    import recorda

    if not callable(getattr(recorda, "call", None)):
        raise ImportError("Recording requires a Recorda version with recorda.call")
    return recorda
