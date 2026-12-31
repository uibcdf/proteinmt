"""Optional scientific libraries and their installation routes."""

LIBRARIES = {
    "networkx": {
        "type": "soft",
        "pypi": "networkx>=3",
        "conda": "networkx>=3",
        "channel": "conda-forge",
    },
    "recorda": {
        "type": "soft",
        "pypi": None,
        "conda": "recorda>=0.3.3",
        "channel": "uibcdf",
    },
    "molsysmt": {
        "type": "soft",
        "pypi": None,
        "conda": "molsysmt>=0.25.0",
        "channel": "uibcdf",
    },
    "pyunitwizard": {
        "type": "soft",
        "pypi": None,
        "conda": "pyunitwizard>=0.29.5",
        "channel": "uibcdf",
    },
}
