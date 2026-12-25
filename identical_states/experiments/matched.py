"""Coordinated measurements against a separately prepared Bell probe."""
from circuits import REGISTERS, Setting


def settings():
    return [Setting(i, "pauli", layout, (15,), axis * 4, (0,))
            for i, layout in enumerate(REGISTERS) for axis in "XYZ"]


if __name__ == "__main__":
    from simulate import run
    run("matched")
