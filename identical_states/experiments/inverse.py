"""Three placements of the inverse Bell preparation."""
from circuits import PAIRS, Setting


def settings():
    return [Setting(g, "inverse", layout, (1, 2, 3)) for g, layout in enumerate(PAIRS)]


if __name__ == "__main__":
    from simulate import run
    run("inverse")
