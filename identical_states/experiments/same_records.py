"""Rescore the same four measurement bits for a mixed Bell reference.

Both sides use the same circuit for all scoring rules. No preparation
labels are available to a rule at scoring time. The Bell target is sampled
independently for the second register on every shot.
"""
import numpy as np

from chip import Chip, Region, MODELS
from circuits import build, signs, swap_sign
from destructive import settings
from plot import FIG, TEAL, RUST, DARK, BLUE, plt
from simulate import BUDGETS, TRIALS, SEED, REFERENCE, CASES, write_csv
from statistics_test import amplification, radius, summarize

Q = REFERENCE[:4]
P = CASES["different"][:4]
# Bit positions 0,1 are the two phase outputs, 2,3 are the parity outputs.
# The two resulting disagreement bits are numbered phase + 2*parity.
BITS = ((1 - signs(16, (3, 12))) / 2).astype(int)
GROUP = BITS @ [1, 2]
INDICATOR = np.eye(4)[GROUP]
SCORES = {"swap": swap_sign()[:, None], "match": 2*INDICATOR[:, :1]-1,
          "four": 2*INDICATOR-1}
NAMES = ("sherbrooke", "torino")


def calibration(chip):
    """Conditional probability of every outcome for each input label pair."""
    region = Region(Chip(chip), range(5))
    jobs = [(build(s, i, j), s.layout) for s in settings() for i, j in np.ndindex(4, 4)]
    result = region.run(jobs)
    audit = [dict(chip=chip, block=b, first=i, second=j, **info)
             for (b, i, j), (_, info) in zip(np.ndindex(3, 4, 4), result)]
    laws = {key: np.array([out[key] for out, _ in result]).reshape(3, 4, 4, 16)
            for key in MODELS}
    # Independent ideal checks for all 16 assignments on every route.
    for i, j in np.ndindex(4, 4):
        for route in laws["ideal"]:
            np.testing.assert_allclose(route[i, j] @ INDICATOR, np.eye(4)[i ^ j], atol=1e-11)
            np.testing.assert_allclose(route[i, j] @ swap_sign(), float(i == j), atol=1e-11)
    return audit, laws


def study(chip, model, law):
    # Integrate out the independent reference. Keep the joint four-bit outcomes.
    response = np.einsum("gijk,j->gik", law, Q)
    baseline = Q @ response
    factors, records, rates = {}, [], []
    for key, score in SCORES.items():
        A = (response @ score).transpose(0, 2, 1).reshape(-1, 4)
        blocks = np.repeat(np.arange(3), score.shape[1])
        factors[key] = amplification(A, blocks)
        assert np.isfinite(factors[key]) == (key == "four")
        if key == "four" and model == "ideal":
            np.testing.assert_allclose(A[:4], 2*Q[np.bitwise_xor.outer(range(4), range(4))]-1)
    for case, weights in [("same", Q), ("different", P)]:
        candidate = weights @ response
        if model == "ideal":
            np.testing.assert_allclose(candidate @ swap_sign(), .39)
            expected = [.39, .29, .19, .13] if case == "same" else [.39, .23, .23, .15]
            for row in candidate:
                np.testing.assert_allclose(row @ INDICATOR, expected)
        for g, row in enumerate(candidate):
            records.append(dict(chip=chip, profile=model, case=case, block=g,
                                swap_mean=row @ swap_sign(),
                                **{f"group_{k}": x for k, x in enumerate(row @ INDICATOR)},
                                **{f"raw_{i}": x for i, x in enumerate(row)}))
        for N in BUDGETS:
            m = N // 6
            assert m*6 == N
            rng = np.random.default_rng([SEED, 704, NAMES.index(chip), MODELS.index(model),
                                         int(case == "different"), N])
            # One paired draw of counts per trial and placement. Scores never resample.
            counts = np.stack([rng.multinomial(m, a, TRIALS) - rng.multinomial(m, b, TRIALS)
                               for a, b in zip(candidate, baseline)])
            for key, score in SCORES.items():
                gaps = np.abs(counts @ score).max(axis=2) / m
                F = 3 * score.shape[1]
                tau = radius(F, m)
                factor = factors[key]
                stats = summarize(gaps, tau, factor if np.isfinite(factor) else None, .1)
                rates.append(dict(chip=chip, profile=model, case=case, budget=N,
                                  trials=TRIALS, m=m, scoring=key, F=F, threshold=tau,
                                  K=factor, max_mean_gap=abs((candidate-baseline) @ score).max(),
                                  **{k: stats.get(k, "") for k in
                                     ("reject","masked","inflated","close","far","median_upper")}))
                if case == "same":
                    assert stats["inflated"] < .05
    return records, rates


def draw(records, rates):
    fig, ax = plt.subplots(figsize=(6.45, 2.15))
    fig.subplots_adjust(left=.09, right=.99, bottom=.20, top=.83)
    for idx, (case, label, color) in enumerate([("same","Target with target",DARK),
                                                ("different","Candidate with target",TEAL)]):
        record = next(r for r in records if r["case"] == case and r["profile"]=="ideal")
        values = [record[f"group_{j}"]*100 for j in range(4)]
        bars = ax.bar(np.arange(4) + (idx-.5)*.33, values, width=.305, label=label, color=color)
        ax.bar_label(bars, fmt="%.0f", padding=2, color=color, weight="bold")
    ax.set(ylim=(0, 47), yticks=[0, 10, 20, 30, 40], ylabel="Expected count per 100")
    ax.set_xticks(range(4), ["Same label", "Sign only", "Letter only", "Both differ"])
    ax.legend(ncol=2, loc="upper center", frameon=False, bbox_to_anchor=(.5,1.25))
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#d8e4e9", lw=.65)
    ax.tick_params(length=0)
    for ext in ("pdf","png"):
        fig.savefig(FIG / f"bell_counts.{ext}", dpi=220)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(6.48, 2.45), sharey=True)
    fig.subplots_adjust(left=.09, right=.98, bottom=.23, top=.68, wspace=.14)
    for ax, name in zip(axes, NAMES):
        con = [r for r in rates if r["profile"]=="snapshot" and r["chip"]==name
               and r["case"]=="different"]
        for key, label, color, marker, col in [
                ("four","Four counts",TEAL,"o","reject"),
                ("four","After masking",BLUE,"s","masked"),
                ("swap","SWAP sign",RUST,"x","reject"),
                ("match","Match alone",DARK,"+","reject")]:
            y = [r[col]*100 for r in con if r["scoring"]==key]
            ax.plot(range(len(y)), y, color=color, marker=marker, markersize=4,
                    label=label, lw=1.6, linestyle="--" if col=="masked" else "-")
        ax.set(ylim=(-5,105), yticks=[0,25,50,75,100], xlabel="Total circuit executions")
        ax.set_xticks([0,2,4,6,9],["3.8k","15k","60k","242k","1.94M"],fontsize=7)
        ax.set_title(name.title(), fontsize=9.5)
        ax.grid(axis="y",color="#d8e4e9", lw=.65)
        ax.tick_params(length=0)
    axes[0].set_ylabel("Detected changes (%)")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=4, frameon=False)
    for ext in ("pdf","png"):
        fig.savefig(FIG / f"same_records.{ext}", dpi=220)
    plt.close(fig)


def run():
    circuits, records, rates = [], [], []
    for name in NAMES:
        audit, laws = calibration(name)
        circuits.extend(audit)
        for model, law in laws.items():
            probs, rows = study(name, model, law)
            records.extend(probs)
            rates.extend(rows)
    write_csv("same_records_circuits.csv", circuits)
    write_csv("same_records_laws.csv", records)
    write_csv("same_records.csv", rates)
    draw(records, rates)
    print("Verified all ordered Bell inputs and the three scoring rules on each device.")
    for r in rates:
        if r["case"] == "different" and r["profile"] == "snapshot" and r["budget"] == 30240:
            print(r["chip"], r["scoring"], r["K"], r["reject"], r["masked"])


if __name__ == "__main__":
    run()
