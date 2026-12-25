"""Control for the tilted design. Repeat a complete XYZ scan on each layout."""
from circuits import PAIRS, Setting


def settings():
    return [Setting(i, "pauli", layout, (3,), axis * 2)
            for i, layout in enumerate(PAIRS) for axis in "XYZ"]


if __name__ == "__main__":
    from simulate import run
    run("repeat")
