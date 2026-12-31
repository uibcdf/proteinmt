"""Reproduce a fixed, local CPU control for 5IP4. No provider is installed here."""

import argparse
import hashlib
import json
import os
import socket
import struct
import subprocess
import sys
import tempfile
from importlib import metadata, util
from pathlib import Path
from time import perf_counter

from devguide.evidence.offline_guard import deny_network

CHECKPOINT = "epoch099_val_loss1107.08.ckpt"
WEIGHTS_SHA256 = "3209c42d91a77dc5828618c7835ebc5dd912f56d43d0111d3c3c36138d9739a8"
INPUT_SHA256 = "7f082c344ebaec443f304d85a4d29b7c3478d7b2e0b9b75a176eea13b10ce9fe"
OUTPUT_SHA256 = "0bfbdb530950cf950b97ff7f729db42da7b0ae8e6cd267ad67243555a5b5209f"
VERSIONS = {
    "metapredict": "3.1.1",
    "torch": "2.12.1+cpu",
    "protfasta": "0.1.27",
    "getSequence": "3.0.1",
}
OPTIONS = dict(
    version="V3",
    device="cpu",
    normalized=True,
    round_values=False,
    return_numpy=True,
    return_domains=False,
)


def _installed_root(name, version):
    distribution = metadata.distribution(name)
    if distribution.version != version:
        raise RuntimeError(f"expected {name} {version}, found {distribution.version}")
    root = Path(distribution.locate_file(name)).resolve()
    spec = util.find_spec(name)
    if (
        not spec
        or not spec.origin
        or Path(spec.origin).resolve() != root / "__init__.py"
    ):
        raise RuntimeError(f"{name} import does not match the installed distribution")
    return root


def _check_weights(path):
    if (
        path.stat().st_size != 787781
        or hashlib.sha256(path.read_bytes()).hexdigest() != WEIGHTS_SHA256
    ):
        raise ValueError("different metapredict V3 checkpoint")


def _check_input(sequence):
    if hashlib.sha256(sequence.encode("ascii")).hexdigest() != INPUT_SHA256:
        raise ValueError("expected the complete 91-position 5IP4 construct")


def _provider_files():
    from depdigest import check_dependency

    check_dependency(
        "metapredict",
        pypi_name="metapredict==3.1.1",
        conda_name=None,
        caller="5IP4 installed CPU control",
        doc_url="devguide/evidence/metapredict_check.md",
    )
    roots = {name: _installed_root(name, version) for name, version in VERSIONS.items()}
    checkpoint = roots["metapredict"] / "backend" / "networks" / CHECKPOINT
    _check_weights(checkpoint)
    return checkpoint


def _nonstandard_control(provider):
    """Observe both 3.1.1 entry points on one synthetic record."""
    original = "ACDUEF"
    try:
        provider.predict_disorder(original, **OPTIONS)
    except ValueError as exc:
        if "Invalid amino acid detected: U" not in str(exc):
            raise
    else:
        raise RuntimeError("direct call accepted U")
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "control.fasta"
        path.write_text(f">control\n{original}\n", encoding="ascii")
        ((label, (effective, values)),) = provider.predict_disorder_stream(
            str(path), **OPTIONS
        )
    if label != "control" or effective != "ACDCEF":
        raise RuntimeError("different FASTA preprocessing")
    return original, effective, values.tolist()


def _guarded_provider():
    """Install the offline audit hook in a fresh worker before importing V3."""
    if "metapredict" in sys.modules:
        raise RuntimeError("provider loaded before the worker checks")
    opened, blocked = [], []

    def observe(event, args):
        if event.startswith("socket."):
            if event == "socket.__new__" and args[1] == socket.AF_INET6:
                blocked.append("IPv6 socket")
            else:
                blocked.append(event)
            deny_network(event, args)
        if event in {"subprocess.Popen", "os.posix_spawn", "os.system", "os.fork"}:
            blocked.append(
                "fc-list"
                if event == "subprocess.Popen" and args[0] == "fc-list"
                else event
            )
            raise PermissionError(event)
        if event == "open" and str(args[0]).endswith((".ckpt", ".pt")):
            opened.append(Path(args[0]).resolve())

    sys.addaudithook(observe)
    checkpoint = _provider_files()
    opened.clear()  # Exclude our own digest read.
    start = perf_counter()
    import metapredict

    imported = perf_counter()
    if metapredict.metapredict_networks["V3"]["weights"] != CHECKPOINT:
        raise RuntimeError("V3 points to a different asset")
    return metapredict, checkpoint, opened, blocked, imported - start


def _worker():
    """Executed only in a fresh interpreter. Send the two profiles to the parent."""
    from resource import RUSAGE_SELF, getrusage

    sequence = sys.stdin.read()
    _check_input(sequence)
    metapredict, checkpoint, opened, blocked, import_s = _guarded_provider()
    imported = perf_counter()
    first = metapredict.predict_disorder(sequence, **OPTIONS)
    predicted = perf_counter()
    repeated = metapredict.predict_disorder(sequence, **OPTIONS)
    if not opened or set(opened) != {checkpoint}:
        raise RuntimeError("could not verify the actual checkpoint read")
    if first.shape != (len(sequence),) or first.dtype.str != "<f4":
        raise ValueError("unexpected V3 output shape or precision")
    if (
        repeated.shape != first.shape
        or repeated.dtype != first.dtype
        or repeated.tobytes() != first.tobytes()
    ):
        raise ValueError("repeat changed the profile")
    control = _nonstandard_control(metapredict)
    if set(blocked).difference({"IPv6 socket", "fc-list"}):
        raise RuntimeError(f"unexpected network or process operation: {blocked}")
    print(
        json.dumps(
            {
                "values": first.tolist(),
                "control": control,
                "blocked": blocked,
                "import_s": round(import_s, 4),
                "first_call_s": round(predicted - imported, 4),
                "peak_kib": getrusage(RUSAGE_SELF).ru_maxrss,
            },
            allow_nan=False,
        )
    )


def _run(sequence):
    _check_input(sequence)
    with tempfile.TemporaryDirectory() as cache:
        process = subprocess.run(
            [
                sys.executable,
                "-B",
                "-c",
                "from devguide.evidence.metapredict_check import _worker; _worker()",
            ],
            input=sequence,
            stdout=subprocess.PIPE,
            text=True,
            timeout=90,
            check=True,
            env={
                **os.environ,
                "CUDA_VISIBLE_DEVICES": "",
                "OMP_NUM_THREADS": "1",
                "MKL_NUM_THREADS": "1",
                "OPENBLAS_NUM_THREADS": "1",
                "TORCH_FORCE_WEIGHTS_ONLY_LOAD": "1",
                "TORCH_HOME": cache,
                "MPLCONFIGDIR": cache,
                "XDG_CACHE_HOME": cache,
                "TMPDIR": cache,
            },
        )
    return json.loads(process.stdout)


def _review(sequence, effective, values):
    from proteinmt.biophysics import PositionProfile, review_position_profile

    profile = PositionProfile(
        method=f"metapredict 3.1.1 V3 CPU {WEIGHTS_SHA256}",
        endpoint="intrinsic disorder",
        scale="clipped to [0, 1], unrounded, higher suggests greater disorder",
        effective_sequence=effective,
        values=values,
    )
    if any(value is None or not 0 <= value <= 1 for value in profile.values):
        raise ValueError("score outside the declared range")
    return review_position_profile(sequence, profile)


def _check_result(sequence, letters, result, projection):
    control = _review(*result["control"])
    if control.mismatch_positions != (3,) or control.values is not None:
        raise RuntimeError("FASTA mismatch was not withheld")
    review = _review(sequence, letters, result["values"])
    if review.coverage != 1:
        raise RuntimeError("expected a score at all 91 positions")
    digest = hashlib.sha256(struct.pack("<91f", *review.values)).hexdigest()
    if digest != OUTPUT_SHA256:
        raise ValueError(f"different CPU profile: {digest}")
    for group in (298, 378):
        if review.for_group(projection, group) is not review.for_position(83):
            raise RuntimeError("expected a common position on both copies")
    left, right = review.placements_for_position(projection, 84)
    if (left.status, right.group_index) != ("gap", 379) or review.for_group(
        projection, 379
    ) is not review.for_position(84):
        raise RuntimeError("unexpected 5IP4 placement")
    return digest


def verify_installed():
    """Check one sequence and the independently deposited input in two processes."""
    from devguide.evidence.dcx_domains import dcx_intervals, load_5ip4
    from proteinmt.family import project_family_environment

    _provider_files()
    full, _, _ = dcx_intervals()
    sequence = full.sequence[169:260]
    system, construct, _ = load_5ip4()
    deposited = construct.sequence
    _check_input(sequence)
    _check_input(deposited)
    projection = project_family_environment(
        system, None, reference_sequence=deposited, selection=[298, 378, 379]
    )
    results = {}
    for route, letters in (("sequence", sequence), ("deposited", deposited)):
        result = _run(letters)
        results[route] = {
            "sha256": _check_result(sequence, letters, result, projection),
            **{
                k: result[k]
                for k in ("import_s", "first_call_s", "peak_kib", "blocked")
            },
        }
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--installed", action="store_true", help="run the fixed Linux CPU control"
    )
    if parser.parse_args().installed:
        sys.addaudithook(deny_network)
        print(json.dumps(verify_installed(), indent=2))
    else:
        print("Recorded 5IP4 CPU control, no model executed")
        print("V3 checkpoint SHA-256", WEIGHTS_SHA256)
        print("91 unrounded float32 scores SHA-256", OUTPUT_SHA256)


if __name__ == "__main__":
    main()
