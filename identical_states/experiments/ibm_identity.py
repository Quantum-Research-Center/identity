"""Prospective two-stage test. Default is local Aer, remote needs --submit.

Use --backend and --pairs to specify calibrated physical edges. First run
balanced calibration circuits. Freeze the best fixed axis per edge. On new
circuits run independent null and 15% mixture trials with disjoint shots.
Job identifiers, circuits, metadata, outcomes and trial decisions are saved.
"""
import argparse
from collections import defaultdict
from datetime import datetime, timezone
import json
from pathlib import Path
import numpy as np
from qiskit import QuantumCircuit, transpile, qasm3
from qiskit_ibm_runtime import SamplerV2, QiskitRuntimeService
from qiskit_ibm_runtime.fake_provider import FakeTorino
from qiskit_aer import AerSimulator
from noisy_identity import summarize, PAIRS, exact_bounds

SEED=241219


def prepare(axis,label):
    circ=QuantumCircuit(2,2)
    circ.h(0)
    circ.cx(0,1)
    if label:
        circ.x(1)
        circ.z(0)
    circ.barrier()
    if axis=="X":
        circ.h([0,1])
    circ.measure([0,1],[0,1])
    return circ


def plan(backend,pairs):
    compiled={}
    sites={}
    for pair in pairs:
        a,b=map(int,pair.split("-"))
        links=[]
        for gate in ("cz","ecr","cx"):
            if gate in backend.operation_names:
                for edge in [(a,b),(b,a)]:
                    if edge in backend.target[gate]:
                        op=backend.target[gate][edge]
                        links.append([gate,*edge,op.error,op.duration])
        if not links:
            raise ValueError(f"{pair} is not a direct native link on {backend.name}.")
        sites[pair]=dict(links=links,readout=[backend.target['measure'][i,].error for i in (a,b)])
        for axis in "XZ":
            for label in (0,1):
                qc=transpile(prepare(axis,label),backend,initial_layout=[a,b],routing_method="none",
                             optimization_level=1,seed_transpiler=SEED)
                assert sum(x.operation.num_qubits==2 and x.operation.name!="barrier" for x in qc.data)==1
                wires=[qc.find_bit(x.qubits[0]).index for x in qc.data if x.operation.name=="measure"]
                assert set(wires)=={a,b}
                compiled[pair,axis,label]=qc
    return compiled,sites


def save(path, obj):
    path.write_text(json.dumps(obj, indent=2, allow_nan=False, default=lambda x:x.item())+"\n")


def run(args):
    if args.submit:
        if not args.backend:
            raise ValueError("A live backend name is required.")
        service=QiskitRuntimeService(name=args.profile) if args.profile else QiskitRuntimeService()
        backend=service.backend(args.backend)
        if backend.configuration().simulator:
            raise ValueError("Live mode requires a hardware backend.")
        sampler=SamplerV2(mode=backend)
    else:
        if args.backend or args.profile:
            raise ValueError("Local runs use FakeTorino. Live mode requires --submit.")
        backend=FakeTorino()
        simulator=AerSimulator.from_backend(backend,method="matrix_product_state",
                           max_parallel_threads=1, seed_simulator=SEED)
    pairs=args.pairs
    if len(pairs)!=len(set(pairs)) or args.trials<1:
        raise ValueError("Use distinct pairs and positive trial counts.")
    compiled,sites=plan(backend,pairs)
    root=args.output
    root.mkdir(parents=True,exist_ok=False)
    save(root/"plan.json",dict(backend=backend.name,live=args.submit,sites=sites,seed=SEED,
          trials=args.trials,created=datetime.now(timezone.utc).isoformat(),gap=.15,
          target="Phi+",alternative="Psi-",calibration_shots=len(pairs)*4*5*2048))
    for (pair,axis,label),qc in compiled.items():
        (root/f"{pair}_{axis}_{label}.qasm").write_text(qasm3.dumps(qc))
    rng=np.random.default_rng(SEED)

    def execute(name,items):
        # Permute within each block. Submission order does not guarantee device order.
        pubs=[(compiled[r["pair"],r["axis"],r["label"]],None,r["shots"]) for r in items]
        save(root/(name+"-order.json"),items)
        print(name,len(items),"circuits,",sum(r["shots"] for r in items),"shots",flush=True)
        if args.submit:
            job=sampler.run(pubs)
            save(root/(name+"-job.json"),dict(id=job.job_id(),backend=backend.name))
            out=job.result()
            bitrows=[p.data.c.get_bitstrings() for p in out]
        else:
            # Batch jobs of equal size. Disjoint seeds avoid reusing any trial stream.
            bitrows=[None]*len(items)
            groups=defaultdict(list)
            for k,r in enumerate(items):
                groups[r["shots"]].append(k)
            for shots,indices in groups.items():
                q=[pubs[k][0] for k in indices]
                out=simulator.run(q,shots=shots,memory=True,seed_simulator=int(rng.integers(2**31))).result()
                for j,k in enumerate(indices):
                    bitrows[k]=out.get_memory(j)
        assert len(bitrows)==len(items)
        save(root/(name+"-bits.json"),bitrows)
        results=[]
        for rec,seq in zip(items,bitrows):
            assert len(seq)==rec["shots"] and set(seq)<={"00","01","10","11"}
            results.append(dict(**rec,odd=sum(bit in ("01","10") for bit in seq)))
        save(root/(name+"-results.json"),results)
        return results

    calibration=[]
    for j in range(5):
        batch=[dict(pair=pair,axis=axis,label=lab,shots=2048,repeat=j) for pair,axis,lab in compiled]
        rng.shuffle(batch)
        calibration.extend(batch)
    records=execute("calibration",calibration)
    summary,intervals,_=summarize(records)
    choices={r["pair"]:r for r in summary if r["chosen"]}
    save(root/"tests.json",summary)
    save(root/"intervals.json",intervals)
    if set(choices)!=set(pairs):
        raise ValueError("Missing design.")
    if any(v['shots']>args.max_shots_per_trial for v in choices.values()):
        raise ValueError("Required trial size exceeds the specified limit. Calibration saved.")
    tests=[]
    for j in range(args.trials):
        batch=[]
        for pair,r in choices.items():
            n=r["shots"]
            for t in [0.,.15]:
                # Labels drawn independently, then grouped for execution. The test
                # only receives the pooled number of odd parities.
                k=int(rng.binomial(n,t))
                for label,size in enumerate((n-k,k)):
                    if size:
                        batch.append(dict(pair=pair,axis=r["axis"],label=label,shots=size,trial=j,t=t))
        rng.shuffle(batch)
        tests.extend(batch)
    outcomes=execute("validation",tests)
    pooled=defaultdict(int)
    for row in outcomes:
        pooled[row["pair"],row["trial"],row["t"]]+=row["odd"]
    decisions=[]
    for (pair,j,t),k in sorted(pooled.items()):
        r=choices[pair]
        reject=k>r["threshold"] or (k==r["threshold"] and rng.random()<r["coin"])
        decisions.append(dict(pair=pair,trial=j,t=t,odd=k,reject=int(reject)))
    save(root/"decisions.json",decisions)
    rates=[]
    for pair in pairs:
        for t in [0.,.15]:
            reject=[r["reject"] for r in decisions if r["pair"]==pair and r["t"]==t]
            assert len(reject)==args.trials
            lo,hi=exact_bounds(sum(reject),len(reject),.05/(4*len(pairs)))
            rates.append(dict(pair=pair,t=t,trials=len(reject),rate=float(np.mean(reject)),
                              low=float(lo),high=float(hi)))
    save(root/"rates.json",rates)
    print("Live IBM QPU" if args.submit else "Local Aer using FakeTorino",root)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True,help="New directory for the two stages")
    parser.add_argument("--pairs",nargs="+",default=PAIRS)
    parser.add_argument("--trials",type=int,default=128)
    parser.add_argument("--max-shots-per-trial",type=int,default=300)
    parser.add_argument("--backend")
    parser.add_argument("--profile")
    parser.add_argument("--submit",action="store_true",help="Submit two real jobs using a configured account")
    run(parser.parse_args())
