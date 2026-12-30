"""Offline Kingston study in Appendix N. No IBM account or Runtime submission.

Use OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 with the pinned environment.
All outputs have a kingston_ prefix. The 2025 studies are left intact.
"""
from concurrent.futures import ThreadPoolExecutor
from copy import copy
from itertools import product
import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit_ibm_runtime.fake_provider import FakeKingston

from chip import Chip, Region, RANKS, ids
from circuits import rotate
from graph_design import designs, columns, write as write_csv
from graph_aer import (ALL_R, Fixed, circuit, fits_for_chip,
                       mixed_direction, run, settings, vector)
from noisy_design import game

def write(name, rows):
    write_csv("kingston_" + name, rows)


ANGLES = (.025, .05, .1, .2, .4, .8)
BASES = ("XX", "ZZ", "XY", "YZ", "ZX")


def selections(chip):
    # Pick independent short regions first. Long paths may intersect.
    used = set()
    rows, selected = [], {}
    for n in (2, 4, 10):
        paths = chip.paths(n)
        for rank, fraction in RANKS.items():
            target = round(fraction * (len(paths)-1))
            k = min((i for i,p in enumerate(paths) if n == 10 or used.isdisjoint(p)),
                    key=lambda i: (abs(i-target), i))
            p = paths[k]
            if n != 10:
                used.update(p)
            selected[n,rank] = p
            rows.append(dict(snapshot=chip.stamp, n=n, region=rank, path=ids(p),
                             path_count=len(paths), rank_from_one=k+1, score=chip.cost(p)))
    assert len(used) == 18
    write("layouts", rows)
    return selected


def placement(chip,p):
    # The same planning approximation as graph_design.layout.
    eta = np.array([1-2*chip.nodes[q]["readout"] for q in p])
    gains = {(i,j):1-4*chip.edges[a,b]["error"]/3 for i,a in enumerate(p)
             for j,b in enumerate(p) if i<j and b in chip.neighbors[a]}
    assert set(gains) == {(i,i+1) for i in range(len(p)-1)}
    return p, eta, gains


def paths(chip, selected):
    rows = []
    for rank, n in product(RANKS, (2,4,6,8,10)):
        path, eta, gains = placement(chip, selected[10,rank][:n])
        _, plans, (single,fixed,switch,ratio,_) = designs(eta,gains)
        _, A, _ = columns(eta,gains)
        _, _, rate, upper = game(A)
        rows.append(dict(region=rank,n=n,path=ids(path),single=single,fixed=fixed,
                         switch=switch,W_ratio=ratio,rate=rate,upper=upper,
                         rate_at_W=(A @ plans["switch"]).min()))
    write("paths", rows)


def check_layout(backend, qc, path, gates):
    c = transpile(qc, backend, initial_layout=list(path), routing_method="none",
                  optimization_level=1, seed_transpiler=241219)
    assert c.count_ops().get("cz",0)==gates
    assert sum(i.operation.num_qubits==2 and i.operation.name!="barrier" for i in c.data)==gates
    assert [c.find_bit(i.qubits[0]).index for i in c.data if i.operation.name=="measure"]==list(path)


def phase_circuit(axis, phi):
    qc = QuantumCircuit(2,2)
    qc.h(0)
    qc.cx(0,1)
    qc.rz(phi,0)
    qc.barrier()
    for q,label in enumerate(axis):
        rotate(qc,q,label)
    qc.measure([0,1],[0,1])
    return qc


def phase(chip, backend, selected):
    means, contrasts, fits = [], [], []
    for rank in RANKS:
        pair = selected[2,rank]
        region = Region(chip,pair)
        keys = list(product(BASES, (0., *ANGLES, *[-x for x in ANGLES])))
        circuits = [(phase_circuit(*key), (0,1)) for key in keys]
        for qc,_ in circuits:
            check_layout(backend,qc,pair,1)
        laws = region.run(circuits, models=("ideal","snapshot"))
        m = {}
        for (axis,phi),(obs,meta) in zip(keys,laws):
            assert meta["gates"]==1 and meta["measured"]==ids(pair)
            v = {k: prob @ [1,-1,-1,1] for k,prob in obs.items()}
            ideal = dict(XX=np.cos(phi), ZZ=1., XY=np.sin(phi), YZ=0., ZX=0.)
            np.testing.assert_allclose(v["ideal"], ideal[axis], atol=1e-12)
            m[axis,phi] = v["snapshot"]
            means.append(dict(region=rank,pair=ids(pair),basis=axis,phase=phi,**v))
        for axis in BASES:
            grid = np.array([p for ax,p in keys if ax==axis])
            M = np.column_stack((np.ones(len(grid)),np.cos(grid),np.sin(grid)))
            y = np.array([m[axis,p] for p in grid])
            params = np.linalg.lstsq(M,y,rcond=None)[0]
            residual = max(abs(y-M @ params))
            assert residual < 1.e-12
            fits.append(dict(region=rank,pair=ids(pair),basis=axis,offset=params[0],
                             cosine=params[1],sine=params[2],residual=residual))
        for phi in ANGLES:
            # Independent settings. A common XX(0) induces covariance across phases.
            a,b = m["XY",phi],m["XY",-phi]
            u,v,z = m["XX",phi],m["XX",-phi],m["XX",0.]
            for budget,baseline in [(2048,2048),(32768,65536)]:
                contrasts.append(dict(region=rank,pair=ids(pair),phi=phi,shots=budget,
                                      baseline=baseline,xy=(a-b)/2,xx=z-(u+v)/2,
                                      se_xy=np.sqrt((2-a*a-b*b)/(4*budget)),
                                      se_xx=np.sqrt((2-u*u-v*v)/(4*budget)+(1-z*z)/baseline)))
    write("phase_means",means)
    write("phase",contrasts)
    write("harmonics",fits)


def four_site(chip, backend, selected):
    checks, fits, tasks = [], [], []
    change = np.zeros_like(ALL_R)
    change[3*4**3-1] = .30
    alternatives = dict(null=ALL_R,spread=vector(4,4),single_site=change)
    # Post hoc sensitivity checks. Preserve the original high-score path.
    occupied = set(i for (n,k),p in selected.items()
                   if n==2 or (n==4 and k!="high") for i in p)
    candidates = chip.paths(4)
    target = round(.9*(len(candidates)-1))
    replacement = min((i for i,p in enumerate(candidates)
                       if occupied.isdisjoint(p) and all(chip.nodes[q]["sx"]<1 for q in p)),
                      key=lambda i: (abs(i-target),i))
    configs = [(key,chip,selected[4,key]) for key in RANKS]
    # Remove only the error channel following SX on 131, not the gate.
    ideal_sx = copy(chip)
    ideal_sx.errors = chip.errors.copy()
    del ideal_sx.errors["sx",(131,)]
    configs.extend([("ideal_sx131",ideal_sx,selected[4,"high"]),
                    ("rescreened",chip,candidates[replacement])])
    for rank,device,p in configs:
        cfg = placement(device,p)
        path, eta, gains = cfg
        choices,plans,_ = designs(eta,gains)
        for matching in choices:
            for parts in settings(matching):
                check_layout(backend,circuit(parts),path,len(matching))
        table = fits_for_chip(device,rank,mixed_direction(4),fits,checks,
                              placement=cfg)["snapshot"]
        for label,w in plans.items():
            meta = dict(chip="kingston",placement=rank,profile="snapshot",
                        path=ids(path),copies=32768,plan=label)
            # Stream numbers disjoint from the historical graph_aer study.
            tasks.append((1000+len(tasks),meta,Fixed(table,choices,w,32768),alternatives))
    write("checks",checks)
    write("fits",fits)
    with ThreadPoolExecutor(max_workers=3) as pool:
        results = list(pool.map(run,tasks))
    write("trials",[r for block,_ in results for r in block])
    write("rotations",[r for _,block in results for r in block])


if __name__=="__main__":
    backend=FakeKingston()
    chip=Chip("kingston",backend=backend)
    assert chip.stamp.startswith("2026-04-15"), "Use the snapshot in the pinned Runtime release"
    selected=selections(chip)
    write("nodes",list(chip.nodes.values()))
    write("edges",list(chip.edges.values()))
    phase(chip,backend,selected)
    paths(chip,selected)
    four_site(chip,backend,selected)
