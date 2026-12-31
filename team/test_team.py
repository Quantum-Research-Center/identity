"""Checks for the team's code. No IBM account or chip time.   python -m pytest -q"""
import argparse
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from qiskit.quantum_info import Statevector

import block_check
import command_test
import common
import phase_experiment as phase


def ideal_mean(axes, phi):
    qc = phase.circuit(axes, phi)
    qc.remove_final_measurements()
    p = Statevector(qc).probabilities_dict()
    return sum(v if k in ("00", "11") else -v for k, v in p.items())


@pytest.mark.parametrize("phi", [-.8, -.2, 0., .4])
def test_circuits_match_the_paper(phi):
    assert ideal_mean("XY", phi) == pytest.approx(np.sin(phi), abs=1e-12)
    assert ideal_mean("XX", phi) == pytest.approx(np.cos(phi), abs=1e-12)
    assert ideal_mean("ZZ", phi) == pytest.approx(1, abs=1e-12)


def fake_rows(gain, offset, seed=1, shots=4096, blocks=8, drift=0.):
    rng = np.random.default_rng(seed)
    rows = []
    for r in phase.schedule(phase.PHASES, blocks, shots):
        ideal = np.sin(r["phi"]) if r["axes"] == "XY" else np.cos(r["phi"])
        p = (1 + gain * ideal + offset + drift * (r["block"] - blocks / 2) / blocks) / 2
        k = int(rng.binomial(shots, np.clip(p, 0, 1)))
        rows.append(dict(r, counts={"00": k, "01": shots - k}))
    return rows


def test_offset_cancels_and_slopes_differ():
    out = phase.analyse(fake_rows(.9, .05), draws=500)
    assert out["gain_xy"] == pytest.approx(.9, abs=.02)
    assert out["gain_xx"] == pytest.approx(.9, abs=.03)
    assert .8 < out["slope_xy"] < 1.05 and 1.7 < out["slope_xx"] < 2.3


def test_drift_is_noticed():
    assert phase.analyse(fake_rows(.9, 0, drift=.1), draws=50)["drift_p"] < 1e-3


def test_a_signal_below_zero_is_saved_not_lost(tmp_path):
    """Too few shots can push a small signal below zero, so no slope exists."""
    for blocks, plan_seed in ((1, 0), (2, 1), (2, 2), (2, 3)):
        rows = fake_rows(.05, 0, plan_seed, shots=64, blocks=blocks)
        out = phase.analyse(rows, draws=200)
        phase.write(tmp_path, out, dict(backend="x", live=False, pair="0-1", created="now"))
        assert len(common.load(tmp_path / "summary.json")["table"]) == 3
    assert common.clean({"a": [float("nan"), np.float64(2.)], "b": float("inf")}) == {"a": [None, 2.], "b": None}


def test_error_bars_are_honest():
    hits = 0
    for seed in range(60):
        r = phase.analyse(fake_rows(.93, .01, seed), draws=200)["table"][0]
        hits += abs(r["xy"] - .93 * np.sin(.2)) < 1.96 * r["xy_se"]
    assert hits >= 50


def block_rows(link, seed=3, shots=4096, blocks=8):
    """link = probability that an error on A also flips the first bit of B."""
    rng = np.random.default_rng(seed)
    rows = []
    for r in block_check.schedule(blocks, shots):
        a = rng.integers(2, size=shots)
        ea = rng.random(shots) < .05
        b = rng.integers(2, size=shots)
        eb = (rng.random(shots) < .05) ^ (ea & (rng.random(shots) < link))
        A = [f"{x ^ e}{x}" for x, e in zip(a, ea.astype(int))]
        B = [f"{x ^ e}{x}" for x, e in zip(b, eb.astype(int))]
        s = A if r["which"] == "A" else B if r["which"] == "B" else [y + x for x, y in zip(A, B)]
        k, v = np.unique(s, return_counts=True)
        rows.append(dict(r, counts=dict(zip(k.tolist(), v.tolist()))))
    return rows


def test_block_check_finds_a_planted_link():
    out = block_check.analyse(block_rows(.5))
    assert min(r["p_adjusted"] for r in out if r["test"].startswith("independent")) < 1e-3


def test_block_check_false_alarms():
    bad = sum(min(r["p_adjusted"] for r in block_check.analyse(block_rows(0, s, 1024, 2))) < .05
              for s in range(60))
    assert bad <= 9


def test_pairs_are_direct_and_separate():
    backend = common.practice_backend()
    good = {r[1] for r in common.links(backend)}
    pairs = common.choose_pairs(backend)
    assert len({q for p in pairs for q in p}) == 6 and set(pairs) <= good
    a, b = common.neighbours(backend)
    assert not set(a) & set(b) and {a, b} <= good


def test_time_limit_blocks_long_jobs():
    args = argparse.Namespace(yes=True)
    with pytest.raises(SystemExit):
        common.confirm(common.MAX_SECONDS + 1, SimpleNamespace(name="x"), args)


def test_every_default_job_fits():
    for items in (phase.schedule(phase.PHASES, 8, 4096), block_check.schedule(8, 4096)):
        assert common.estimate_seconds(items) < common.MAX_SECONDS


def test_live_path_with_a_stand_in(monkeypatch, tmp_path):
    """Send the job through SamplerV2 to a local copy of the chip, then resume it."""
    chip = common.practice_backend()
    monkeypatch.setattr(common, "service_for", lambda a: SimpleNamespace(backend=lambda n: chip))
    root = tmp_path / "live"
    monkeypatch.setattr("sys.argv", ["phase_experiment.py", "--submit", "--yes", "--backend",
                        "ibm_kingston", "--blocks", "2", "--shots", "64", "--output", str(root)])
    phase.main()
    assert common.load(root / "plan.json")["live"] and (root / "job.json").exists()
    assert (root / "table.tex").exists() and (root / "phase.pdf").exists()
    assert (root / "chip.json").exists() and (root / "circuits.qpy").exists()
    monkeypatch.setattr("sys.argv", ["phase_experiment.py", "--resume", str(root)])
    phase.main()


def test_mixed_shots_are_dealt_out_once():
    """Every trial gets its own shots, in order, from equal chunks."""
    a, b = object(), object()
    pubs = [(a, None, 3), (b, None, 200), (a, None, 5), (a, None, 260)]
    sent = []

    class Sampler:
        def run(self, items):
            sent.extend(items)
            count = {}
            parts = []
            for qc, _, shots in items:
                n = count.get(id(qc), 0)
                count[id(qc)] = n + shots
                bits = [f"{'a' if qc is a else 'b'}{n + j}" for j in range(shots)]
                parts.append(SimpleNamespace(data=SimpleNamespace(
                    c=SimpleNamespace(get_bitstrings=lambda v=bits: v))))
            return SimpleNamespace(job_id=lambda: "x", result=lambda: parts)

    wrapper = object.__new__(command_test.EqualShots)
    wrapper.sampler = Sampler()
    out = [p.data.c.get_bitstrings() for p in wrapper.run(pubs).result()]
    assert {s for _, _, s in sent} == {256} and len(sent) == 3
    assert [len(v) for v in out] == [3, 200, 5, 260]
    used = out[0] + out[2] + out[3]
    assert used == [f"a{j}" for j in range(268)]


def test_signed_check_accepts_the_paper_and_catches_a_hidden_line():
    """A straight-line part in XX cancels in the averaged signal. The signed fit must see it."""
    good = phase.signed_fit(fake_rows(.9, .03))
    assert abs(good["XX"]["sine"]) < 4 * good["XX"]["sine_se"]
    assert good["XY"]["sine"] == pytest.approx(.9, abs=.02)
    assert all(r["passed"] for r in good["check"])
    rng, rows = np.random.default_rng(5), []
    for r in fake_rows(.9, .03):
        if r["axes"] == "XX":
            mean = .9 * np.cos(r["phi"]) + .15 * np.sin(r["phi"])
            k = int(rng.binomial(r["shots"], (1 + mean) / 2))
            r = dict(r, counts={"00": k, "01": r["shots"] - k})
        rows.append(r)
    bad = phase.signed_fit(rows)
    assert bad["XX"]["sine"] == pytest.approx(.15, abs=.02)
    assert not bad["check"][0]["passed"]


def test_chip_data_are_saved_before_the_run(tmp_path):
    from qiskit import qpy
    backend = common.practice_backend()
    pair = common.links(backend)[0][1]
    circuits = {ax: common.compile_on(phase.circuit(ax, .2), pair, backend) for ax in ("XY", "XX")}
    common.save_chip(tmp_path, backend, circuits)
    chip = common.load(tmp_path / "chip.json")
    assert chip["calibration_time"] and len(chip["qubits"]) == 156 and chip["links"]
    with open(tmp_path / "circuits.qpy", "rb") as f:
        back = qpy.load(f)
    assert back == list(circuits.values()) and common.load(tmp_path / "circuits.json") == ["XY", "XX"]


def test_bad_sx_gate_is_skipped():
    backend = common.practice_backend()
    bad = {q[0] for q, p in backend.target["sx"].items() if p and p.error and p.error >= .15}
    assert bad and not bad & {q for r in common.links(backend) for q in r[1]}
