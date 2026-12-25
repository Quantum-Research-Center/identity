"""Three Pauli axes and four tilted local parity measurements."""
from circuits import PAIRS, Setting


def settings():
    axes = ["XX", "YY", "ZZ", "+++", "+--", "-+-", "--+"]
    return [Setting(i, "pauli" if i < 3 else "tilt", PAIRS[i % 3], (3,), a)
            for i, a in enumerate(axes)]


if __name__ == "__main__":
    from simulate import run
    run("stabilizers")
