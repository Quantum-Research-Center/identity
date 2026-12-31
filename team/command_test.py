"""Experiment 3: Dr. Mithilesh's two-stage Bell test, on a chip that still exists.

His script identical_states/experiments/ibm_identity.py does the science. Its
example pairs (12-18, 80-92, 87-88) belong to ibm_torino, which IBM retired in
April 2026. This helper picks a low, a middle and a high error pair on the
chip you use, estimates the time, and then calls his script unchanged.

It also fixes one problem. With the pinned qiskit-ibm-runtime 0.53.0, all
circuits in a job must have the same number of shots, but his second stage asks
for many different numbers and stops with an error. EqualShots below runs equal
chunks instead and deals the shots out to his trials, using each shot once.

  python command_test.py                      practice (his saved Torino model)
  python command_test.py --submit --backend ibm_kingston     real chip
"""
import argparse
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np

import common

EXPERIMENTS = Path(__file__).resolve().parents[1] / "identical_states" / "experiments"


class EqualShots:
    """Wraps IBM's sampler so that a job with mixed shot counts can run."""
    chunk = 256

    def __init__(self, mode):
        from qiskit_ibm_runtime import SamplerV2
        self.sampler = SamplerV2(mode=mode)
        self.sampler.options.max_execution_time = 300

    def run(self, pubs):
        if len({shots for _, _, shots in pubs}) == 1:
            return self.sampler.run(pubs)
        circuits = {id(qc): qc for qc, _, _ in pubs}
        need = {}
        for qc, _, shots in pubs:
            need[id(qc)] = need.get(id(qc), 0) + shots
        order = [k for k, n in need.items() for _ in range(-(-n // self.chunk))]
        np.random.default_rng(common.SEED).shuffle(order)
        order = [int(k) for k in order]
        job = self.sampler.run([(circuits[k], None, self.chunk) for k in order])
        return SimpleNamespace(job_id=job.job_id, result=lambda: self.deal(pubs, order, job.result()))

    @staticmethod
    def deal(pubs, order, result):
        store = {}
        for k, part in zip(order, result, strict=True):
            store.setdefault(k, []).extend(part.data.c.get_bitstrings())
        used, out = {}, []
        for qc, _, shots in pubs:
            start = used.get(id(qc), 0)
            used[id(qc)] = start + shots
            bits = store[id(qc)][start:start + shots]
            assert len(bits) == shots
            data = SimpleNamespace(c=SimpleNamespace(get_bitstrings=lambda b=bits: b))
            out.append(SimpleNamespace(data=data))
        return out


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    common.add_options(parser, "command")
    parser.add_argument("--pairs", nargs="+")
    parser.add_argument("--trials", type=int, default=128)
    parser.add_argument("--max-shots-per-trial", type=int, default=300)
    args = parser.parse_args()
    if args.resume:
        raise SystemExit("His script cannot resume. Its job ids are saved in the results folder, "
                         "and the counts can be downloaded from the IBM Workloads page.")
    sys.path.insert(0, str(EXPERIMENTS))
    import ibm_identity
    ibm_identity.SamplerV2 = EqualShots
    name = None
    if args.submit:
        backend = common.get_backend(args)
        name = backend.name
        pairs = args.pairs or ["-".join(map(str, p)) for p in common.choose_pairs(backend)]
        calibration = len(pairs) * 4 * 5 * 2048
        worst = calibration + args.trials * 2 * len(pairs) * args.max_shots_per_trial
        print("Pairs (low, middle, high error):", ", ".join(pairs))
        print(f"Stage 1 uses {calibration:,} executions. Both stages use at most {worst:,}.")
        common.confirm(4 + .00035 * worst, backend, args)
    else:
        pairs = args.pairs or ibm_identity.PAIRS
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        root = args.output
    else:
        root = common.new_folder(args)
        root.rmdir()                                # his script creates it
    if args.submit:
        # His script needs a new folder, so the chip data go next to it. He saves the job ids.
        side = root.with_name(root.name + "-chip")
        side.mkdir(parents=True)
        common.save_chip(side, backend)
        print("Chip calibration saved in", side)
    ibm_identity.run(argparse.Namespace(submit=args.submit, backend=name, profile=args.profile,
        pairs=pairs, trials=args.trials, max_shots_per_trial=args.max_shots_per_trial, output=root))
    print("\n pair      15% changed?  rejected    95% interval")
    for r in common.load(root / "rates.json"):
        print(f"  {r['pair']:8s} {'yes' if r['t'] else 'no ':3s}          {100 * r['rate']:5.1f}%"
              f"     {100 * r['low']:.1f} to {100 * r['high']:.1f}%")


if __name__ == "__main__":
    main()
