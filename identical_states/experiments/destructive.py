"""Keep both syndrome bits from an entanglement swapping circuit."""
from circuits import REGISTERS, Setting


def settings():
    return [Setting(i, "bell", layout, (3, 12, 15), probes=(0,))
            for i, layout in enumerate(REGISTERS)]


if __name__ == "__main__":
    from simulate import run
    run("destructive")
