"""Follow-up control. Read each Pauli sign directly or through its neighbor."""
import numpy as np
from chip import Chip, DEVICES, RANKS, MODELS, ids
from reference_bit import SIZE, AXES, response, evaluate, read, write_csv


def run():
    calibration, circuits, summaries = [], [], []
    previous = {(r["chip"], r["placement"], r["profile"], int(r["n"]), r["rule"]): r
                for r in read("reference_bit") if r["schedule"] == "weighted"
                and float(r["tag_error"]) == 0}
    for name in DEVICES:
        chip = Chip(name)
        for rank in RANKS:
            path, = chip.select(rank, SIZE*2)
            fitted = []
            for a, b in zip(path[::2], path[1::2]):
                local, audit = response(chip, (a, b), relay=True)
                fitted.append(local)
                circuits.extend([dict(placement=rank, **r) for r in audit if r["bit"] == "relay"])
            for profile in MODELS:
                controls = {k: np.ones((1, 1)) for k in ["direct", "relay", "select"]}
                for n, local in enumerate(fitted, 1):
                    pair = path[2*n-2:2*n]
                    direct = local[profile, "direct"]
                    relay = local[profile, "relay"]
                    select = direct.copy()
                    for j in range(1, 4):
                        d, r = (abs(x[j, j])/np.sqrt(1-x[j, 0]**2) for x in (direct, relay))
                        if r > d + 1e-12:
                            select[j] = relay[j]
                        calibration.append(dict(chip=name, placement=rank, profile=profile,
                                                pair=ids(pair), axis=AXES[j], direct_gain=d, relay_gain=r,
                                                choose="relay" if r > d+1e-12 else "direct",
                                                **dict(zip(AXES, relay[j]))))
                    for rule, mat in zip(controls, (direct, relay, select)):
                        controls[rule] = np.kron(controls[rule], mat)
                        config = dict(chip=name, placement=rank, path=ids(path[:2*n]), profile=profile,
                                      rule=rule, n=n)
                        row, _ = evaluate(controls[rule], config, "weighted")
                        if rule == "direct":
                            original = previous[name, rank, profile, n, "direct"]
                            for k in ["min_power", "mean_power", "max_power", "false_alarm"]:
                                np.testing.assert_allclose(row[k], float(original[k]), atol=1e-10, rtol=0)
                        else:
                            summaries.append(row)
            print(name, rank, "verified", flush=True)
    assert len(summaries) == 240
    write_csv("relay_circuits.csv", circuits)
    write_csv("relay_response.csv", calibration)
    write_csv("relay.csv", summaries)
    for rule in ("relay", "select"):
        snapshot = [r for r in summaries if r["profile"] == "snapshot" and r["rule"] == rule]
        for baseline in ("keep", "direct"):
            gains = [r["min_power"] - float(previous[r["chip"], r["placement"], "snapshot",
                                                     r["n"], baseline]["min_power"]) for r in snapshot]
            print(rule, "versus", baseline, "wins, ties, losses:",
                  sum(x > 1e-10 for x in gains), sum(abs(x) <= 1e-10 for x in gains),
                  sum(x < -1e-10 for x in gains))


if __name__ == "__main__":
    run()
