"""Two inverse decoders and three complementary local settings."""
from circuits import PAIRS, Setting


def settings():
    decoders = [Setting(i, "inverse", PAIRS[i], (1, 2, 3)) for i in range(2)]
    local = [Setting(i + 2, "pauli", PAIRS[i], (3,), a * 2)
             for i, a in enumerate("XYZ")]
    return decoders + local


if __name__ == "__main__":
    from simulate import run
    run("hybrid")
