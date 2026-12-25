"""Two unknown preparations. Contrast like and unlike pairs in both orders."""
import numpy as np

from circuits import REGISTERS, Setting, swap_sign


def settings():
    # The second probe label is also drawn from the unknown mixtures.
    return [Setting(g, "bell", layout, (1,), probes=tuple(range(5)))
            for g, layout in enumerate(REGISTERS)]


def arms(probabilities, p, q):
    """Randomize AA vs BB in one arm, AB vs BA in the other, on each shot."""
    score = swap_sign()[:, None]
    same = (np.outer(p, p) + np.outer(q, q)) / 2
    cross = (np.outer(p, q) + np.outer(q, p)) / 2
    return (np.einsum("ij,ijk->k", same, probabilities),
            np.einsum("ij,ijk->k", cross, probabilities), score)


if __name__ == "__main__":
    from simulate import run
    run("paired")
