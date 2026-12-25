"""Balanced local Pauli shadows, retaining only three diagonal correlations."""
from circuits import BASES, PAIRS, Setting


def settings():
    # Stratify one cycle over all nine axes. Off-axis shots still cost budget.
    return [Setting(i, "pauli", layout, (3,) if a[0] == a[1] else (), a)
            for i, layout in enumerate(PAIRS) for a in BASES]


if __name__ == "__main__":
    from simulate import run
    run("shadows")
