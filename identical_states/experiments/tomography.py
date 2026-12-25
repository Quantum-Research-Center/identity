"""Full Pauli tomography. Keep marginal signs also when measured repeatedly."""
from circuits import BASES, PAIRS, Setting


def settings():
    return [Setting(i, "pauli", layout, (1, 2, 3), axes)
            for i, layout in enumerate(PAIRS) for axes in BASES]


if __name__ == "__main__":
    from simulate import run
    run("tomography")
