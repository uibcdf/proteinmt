"""Resolve optional providers at the point of use and preserve import errors."""

from depdigest import dep_digest


@dep_digest("molsysmt")
def molecular_tools():
    import molsysmt

    return molsysmt


@dep_digest("pyunitwizard")
def quantities():
    import pyunitwizard

    return pyunitwizard
