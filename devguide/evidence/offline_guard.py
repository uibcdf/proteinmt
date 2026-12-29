"""Check that the study reader runs without model imports or Python networking."""

import importlib
import runpy
import socket
import sys
from pathlib import Path


class BlockModels:
    names = frozenset(("torch", "tensorflow", "deepfrier", "deepfri", "metapredict"))

    def find_spec(self, fullname, path=None, target=None):
        if fullname.partition(".")[0].lower() in self.names:
            raise ImportError(f"blocked model import: {fullname}")


def deny_network(event, args):
    if event in {
        "socket.__new__",
        "socket.getaddrinfo",
        "socket.gethostbyname",
        "socket.gethostbyaddr",
        "socket.getnameinfo",
        "socket.connect",
        "socket.sendto",
        "socket.sendmsg",
    }:
        raise PermissionError(f"blocked socket event: {event}")


def main():
    if BlockModels.names.intersection(sys.modules):
        raise RuntimeError("model already imported before guard")
    sys.meta_path.insert(0, BlockModels())
    sys.addaudithook(deny_network)
    for name in BlockModels.names:
        try:
            importlib.import_module(name)
        except ImportError as exc:
            if str(exc) != f"blocked model import: {name}":
                raise
        else:
            raise RuntimeError("model guard not active")
    try:
        with socket.socket():
            raise RuntimeError("network guard not active")
    except PermissionError as exc:
        if str(exc) != "blocked socket event: socket.__new__":
            raise
    # Resolve the study modules from this checkout even for an absolute script path.
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    runpy.run_module("devguide.evidence.test_replay", run_name="__main__")


if __name__ == "__main__":
    main()
