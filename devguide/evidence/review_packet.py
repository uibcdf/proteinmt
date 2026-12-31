"""Assemble and preflight the unopened independent reading exercise."""

from hashlib import sha256
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from devguide.evidence.region_example import DIGEST, verified_path, verified_source

PINS = {
    "independent_review.md": "387cb3250843f0585a3cff566fc077b2a107df7fbfc651c8471b39b2206768bc",
    "PF00121.26-panel.sto": "d0a29059ea3fe7f58fb53ddc4c22633d0d8a908d471116c82a2160f5bd2b479c",
    "1mbo.pdb.gz": "e058640a0719939e13560416a5d47a3dac5b88b76ac69e5bade4ce7d3192b58f",
    "1tcd.pdb": "6a67597ad4d07d36fad72c7059a80b2297dc1218291b06261cae1f072e3c204d",
    "1tcd.h5msm": DIGEST,
}
MANIFEST = "".join(f"{digest}  {name}\n" for name, digest in PINS.items()).encode(
    "ascii"
)


def verify(path):
    """Check the five exact files without extracting or interpreting any answers."""
    with ZipFile(path) as bundle:
        if sorted(bundle.namelist()) != sorted([*PINS, "SHA256SUMS"]):
            raise ValueError("unexpected, missing or repeated packet member")
        if any(item.file_size > 4_000_000 for item in bundle.infolist()):
            raise ValueError("unexpected packet size")
        if bundle.read("SHA256SUMS") != MANIFEST:
            raise ValueError("unexpected manifest")
        for name, digest in PINS.items():
            if sha256(bundle.read(name)).hexdigest() != digest:
                raise ValueError(f"different {name} fixture")
    return tuple(PINS)


def prepare(path):
    """Build a new packet. Never replace a previous first pass."""
    members = {}
    for name, digest in PINS.items():
        if name.startswith("1tcd."):
            source = verified_source("TcTIM", name, digest)
        else:
            source = verified_path(Path(__file__).with_name(name), digest)
        members[name] = Path(source).read_bytes()
    with ZipFile(path, "x") as bundle:
        for name, data in {**members, "SHA256SUMS": MANIFEST}.items():
            bundle.writestr(ZipInfo(name), data, compress_type=ZIP_DEFLATED)
    return verify(path)
