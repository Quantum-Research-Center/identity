"""Ancilla SWAP with four pure and three mixed Bell probes."""
from circuits import Setting


def settings():
    probes = [(0,), (1,), (2,), (3,), (0, 1), (0, 2), (0, 3)]
    return [Setting(i, "controlled", (0, 1, 3, 4, 2), (1,), probes=p)
            for i, p in enumerate(probes)]


if __name__ == "__main__":
    from simulate import run
    run("controlled")
