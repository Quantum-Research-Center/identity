"""Repeat the key paired comparison with independent null calibration panels."""
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.stats import t
from pooling import CAL, SEED, SCORES, config, make, calibrate, vector, write_csv

BLOCKS, SIZE = 20, 1000


def block(index):
    design, _ = make(config(5))
    target = np.zeros(design.L)

    def simulate(state, replicates, stream):
        rng = np.random.default_rng([SEED, 517, index, stream])
        return design.scores(rng, state, target, replicates)

    levels = calibrate(simulate(target, CAL, 0), .05)
    result = dict(block=index, calibration=CAL, trials_per_case=SIZE, copies=design.budget)
    for key, cut in zip(SCORES, levels):
        result["cut_" + key] = cut
    for stream, (case, state) in enumerate([("null", target), ("spread", vector(5, 5))], 1):
        rates = (simulate(state, SIZE, stream) > levels).mean(axis=0)
        for key, rate in zip(SCORES, rates):
            result[case + "_" + key] = rate
        for key, new, old in [("gain_pairs", "all_pairs", "within_pairs"),
                              ("gain_halves", "split", "within")]:
            result[case + "_" + key] = result[case + "_" + new] - result[case + "_" + old]
    print("Finished panel", index, flush=True)
    return result


def report(rows):
    # Paired within an experiment, independent across calibration panels.
    for case in ("null", "spread"):
        for key in SCORES + ("gain_pairs", "gain_halves"):
            v = 100*np.array([float(row[case + "_" + key]) for row in rows])
            se = v.std(ddof=1)/np.sqrt(len(v))
            margin = t.ppf(.975, len(v)-1)*se
            print(case, key, "mean, standard error, approximate 95% interval in points",
                  np.round([v.mean(), se, v.mean()-margin, v.mean()+margin], 4))


if __name__ == "__main__":
    with ThreadPoolExecutor(max_workers=5) as pool:
        rows = list(pool.map(block, range(BLOCKS)))
    write_csv("pooled_recalibration.csv", rows)
    report(rows)
