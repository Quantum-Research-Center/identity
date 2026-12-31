"""Shared helpers for the team's IBM experiments.

Practice mode (default) runs on this laptop with Qiskit's saved noise data for
ibm_kingston. It needs no account and uses no IBM time.
Live mode (--submit) sends ONE job to a real chip and uses your free minutes.
"""
from collections import Counter
from datetime import datetime, timezone
import json
from pathlib import Path

import numpy as np
from qiskit import transpile

SEED = 20261229
MAX_SECONDS = 240          # refuse any single job estimated above 4 minutes


def add_options(parser, default_name):
    parser.add_argument("--output", type=Path, help="new folder for the results")
    parser.add_argument("--submit", action="store_true", help="use a REAL IBM chip")
    parser.add_argument("--backend", help="IBM chip name, for example ibm_kingston")
    parser.add_argument("--profile", help="name of a saved IBM account")
    parser.add_argument("--resume", type=Path, help="folder of a job that was already sent")
    parser.add_argument("--yes", action="store_true", help="skip the typed confirmation")
    parser.set_defaults(default_name=default_name)


def practice_backend():
    from qiskit_ibm_runtime.fake_provider import FakeKingston
    return FakeKingston()


def service_for(args):
    from qiskit_ibm_runtime import QiskitRuntimeService
    return QiskitRuntimeService(name=args.profile) if args.profile else QiskitRuntimeService()


def get_backend(args):
    if not args.submit:
        return practice_backend()
    service = service_for(args)
    if args.backend:
        return service.backend(args.backend)
    return service.least_busy(operational=True, simulator=False, min_num_qubits=100)


def links(backend):
    """Every usable direct link as (score, (a, b), gate error, readout a, readout b).

    Same screening as the paper: drop gate error >= 15% and readout error >= 25%, and
    drop a qubit without T1 or T2. Appendix N shows that a bad SX gate can spoil a
    good looking qubit, so we also drop a qubit whose SX error is >= 15%.
    The score is gate error + both readout errors. Smaller is better.
    """
    target = backend.target
    gate = next(g for g in ("cz", "ecr", "cx") if g in target.operation_names)
    read = {q[0]: p.error for q, p in target["measure"].items() if p and p.error is not None}
    sx = {q[0]: p.error for q, p in target["sx"].items() if p} if "sx" in target.operation_names else {}
    life = target.qubit_properties or [None] * target.num_qubits
    def usable(q):
        return (q in read and read[q] < .25 and (sx.get(q) is None or sx[q] < .15)
                and life[q] is not None and None not in (life[q].t1, life[q].t2))
    best = {}
    for edge, prop in target[gate].items():
        if prop is None or prop.error is None or prop.error >= .15:
            continue
        a, b = edge
        if not usable(a) or not usable(b):
            continue
        key = tuple(sorted(edge))
        row = (prop.error + read[a] + read[b], key, prop.error, read[key[0]], read[key[1]])
        if key not in best or row < best[key]:
            best[key] = row
    return sorted(best.values())


def choose_pairs(backend):
    """Disjoint low, middle and high error pairs (minimum, median, 90th percentile)."""
    rows = links(backend)
    chosen, used = [], set()
    for start in (0, len(rows) // 2, int(.9 * (len(rows) - 1))):
        row = next(r for r in rows[start:] if not used & set(r[1]))
        chosen.append(row[1])
        used |= set(row[1])
    return chosen


def neighbours(backend):
    """Two good disjoint pairs that sit next to each other on the chip."""
    rows = links(backend)
    edges = {r[1] for r in rows}
    options = []
    for i, r in enumerate(rows):
        for s in rows[i + 1:]:
            if set(r[1]) & set(s[1]):
                continue
            if any(tuple(sorted((a, b))) in edges for a in r[1] for b in s[1]):
                options.append((r[0] + s[0], r[1], s[1]))
                break
    return min(options)[1:]


def compile_on(circuit, sites, backend):
    out = transpile(circuit, backend, initial_layout=list(sites), routing_method="none",
                    optimization_level=1, seed_transpiler=SEED)
    wires = {out.find_bit(x.clbits[0]).index: out.find_bit(x.qubits[0]).index
             for x in out.data if x.operation.name == "measure"}
    expected = {circuit.find_bit(x.clbits[0]).index: sites[circuit.find_bit(x.qubits[0]).index]
                for x in circuit.data if x.operation.name == "measure"}
    assert wires == expected, "The compiler moved a qubit"
    pairs = lambda qc: sum(x.operation.num_qubits == 2 and x.operation.name != "barrier" for x in qc.data)
    assert pairs(out) == pairs(circuit), "The compiler added or removed a two-qubit gate"
    return out


def save_chip(root, backend, circuits=None):
    """Save what Appendix N asks for BEFORE any data are taken.

    chip.json      calibration times, all links with gate errors, all qubit errors
    circuits.qpy   the exact compiled circuits (open with qiskit.qpy.load)
    circuits.json  their names, in the same order
    """
    target = backend.target
    gate = next(g for g in ("cz", "ecr", "cx") if g in target.operation_names)
    err = lambda name, key: getattr(target[name].get(key), "error", None) if name in target.operation_names else None
    life = target.qubit_properties or [None] * target.num_qubits
    try:
        raw = backend.properties()
        raw = raw.to_dict() if raw else None
    except Exception as problem:                   # the target below still has the errors
        print("Full IBM calibration record not saved:", problem)
        raw = None
    save(root / "chip.json", dict(backend=backend.name, saved=datetime.now(timezone.utc).isoformat(),
        calibration_time=raw and raw.get("last_update_date"), two_qubit_gate=gate,
        qubits=[dict(qubit=q, readout=err("measure", (q,)), sx=err("sx", (q,)),
                     t1=getattr(life[q], "t1", None), t2=getattr(life[q], "t2", None))
                for q in range(target.num_qubits)],
        links=[dict(a=a, b=b, error=getattr(p, "error", None)) for (a, b), p in sorted(target[gate].items())],
        ibm_record=raw))
    if circuits:
        from qiskit import qpy
        with open(root / "circuits.qpy", "wb") as f:
            qpy.dump(list(circuits.values()), f)
        save(root / "circuits.json", list(circuits))


def estimate_seconds(items):
    """IBM's rule of thumb: 2 + 0.00035 x (number of circuit executions)."""
    return 2 + .00035 * sum(r["shots"] for r in items)


def clean(x):
    """Replace nan and infinity by null, which JSON can store. Nothing else changes."""
    if hasattr(x, "item"):
        x = x.item()
    if isinstance(x, dict):
        return {k: clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    return None if isinstance(x, float) and not np.isfinite(x) else x


def save(path, obj):
    path.write_text(json.dumps(clean(obj), indent=2, allow_nan=False, default=str) + "\n")


def load(path):
    return json.loads(path.read_text())


def new_folder(args):
    stamp = datetime.now().strftime("%Y%m%d-%H%M%S")
    mode = "live" if args.submit else "practice"
    root = args.output or Path(__file__).resolve().parent / "results" / f"{args.default_name}-{mode}-{stamp}"
    root.mkdir(parents=True, exist_ok=False)
    return root


def confirm(seconds, backend, args):
    print(f"\nREAL CHIP: {backend.name}. Estimated IBM time: {seconds:.0f} s "
          f"({seconds / 60:.1f} of your 10 free minutes).")
    if seconds > MAX_SECONDS:
        raise SystemExit("Too long for one job. Use fewer --shots or --blocks.")
    if not args.yes and input("Type YES to send it: ").strip() != "YES":
        raise SystemExit("Nothing was sent.")


def execute(root, items, circuits, backend, args, plan):
    """Run every item in the given order. items: dicts with 'circuit' (key) and 'shots'."""
    seconds = estimate_seconds(items)
    if args.submit:
        confirm(seconds, backend, args)
    save(root / "plan.json", dict(plan, backend=backend.name, live=bool(args.submit), seed=SEED,
         created=datetime.now(timezone.utc).isoformat(), estimated_seconds=round(seconds, 1),
         executions=sum(r["shots"] for r in items)))
    save(root / "order.json", items)
    save_chip(root, backend, circuits)
    if args.submit:
        from qiskit_ibm_runtime import SamplerV2
        sampler = SamplerV2(mode=backend)
        sampler.options.max_execution_time = int(min(2 * seconds + 30, 540))
        job = sampler.run([(circuits[r["circuit"]], None, r["shots"]) for r in items])
        save(root / "job.json", dict(id=job.job_id(), backend=backend.name))
        print("Sent. Job id", job.job_id(), "is saved. If this window closes, run again with")
        print(f"  --resume {root}")
        return collect(root, items, job)
    from qiskit_aer import AerSimulator
    sim = AerSimulator.from_backend(backend, method="matrix_product_state",
                                    max_parallel_threads=1, seed_simulator=SEED)
    # Run each distinct circuit once and deal its shots out to the blocks in order.
    # The simulated chip never drifts, so this equals running the blocks one by one.
    rng = np.random.default_rng(SEED)
    need, memory, used = {}, {}, {}
    for r in items:
        need[r["circuit"]] = need.get(r["circuit"], 0) + r["shots"]
    for key, shots in need.items():
        out = sim.run(circuits[key], shots=shots, memory=True,
                      seed_simulator=int(rng.integers(2**31))).result()
        memory[key], used[key] = out.get_memory(), 0
        print(".", end="", flush=True)
    print()
    rows = []
    for r in items:
        start = used[r["circuit"]]
        used[r["circuit"]] = start + r["shots"]
        rows.append(dict(r, counts=dict(Counter(memory[r["circuit"]][start:start + r["shots"]]))))
    save(root / "counts.json", rows)
    return rows


def collect(root, items, job):
    result = job.result()
    rows = [dict(r, counts=dict(p.data.c.get_counts())) for r, p in zip(items, result, strict=True)]
    for r in rows:
        assert sum(r["counts"].values()) == r["shots"]
    save(root / "counts.json", rows)
    try:
        save(root / "metrics.json", job.metrics())
    except Exception as err:                       # timing data is useful but optional
        print("Timing data not saved:", err)
    return rows


def resume(args):
    root = args.resume
    if (root / "counts.json").exists():
        return root, load(root / "counts.json")
    job = service_for(args).job(load(root / "job.json")["id"])
    print("Job status:", job.status())
    return root, collect(root, load(root / "order.json"), job)
