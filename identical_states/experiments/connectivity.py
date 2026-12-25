"""Draw the two archived IBM coupling graphs and verify their matching numbers."""
from collections import defaultdict

from plot import DARK, FIG, RUST, TEAL, np, plt, read
from matplotlib.patches import Circle, FancyArrowPatch
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import (connected_components, maximum_bipartite_matching,
                                  shortest_path)
from simulate import write_csv

PALETTE = ("#d7f2eb", "#ffefbb", "#ffc7a8", "#963a27")
LIMITS = (.02, .05, .25)


def certificate(adj, xy):
    """Exhibit equally large matching and vertex cover, proving optimality."""
    side = xy.sum(axis=1) % 2
    i, j = np.nonzero(adj)
    assert np.all(side[i] != side[j])
    left, right = (np.flatnonzero(side == b) for b in (0, 1))
    partner = maximum_bipartite_matching(csr_matrix(adj[np.ix_(left, right)]),
                                         perm_type="column")
    pairs = {int(left[i]): int(right[j]) for i, j in enumerate(partner) if j >= 0}
    reverse = {v: u for u, v in pairs.items()}
    pending = list(set(left) - pairs.keys())
    reached = set(pending)
    while pending:
        u = pending.pop()
        for v in np.flatnonzero(adj[u]):
            if v == pairs.get(u) or v in reached:
                continue
            reached.add(v)
            if v in reverse and reverse[v] not in reached:
                reached.add(reverse[v])
                pending.append(reverse[v])
    cover = (set(left) - reached) | (set(right) & reached)
    assert all(adj[u, v] for u, v in pairs.items())
    assert len(set(pairs) | set(pairs.values())) == 2 * len(pairs)
    assert all(u in cover or v in cover for u, v in zip(i, j))
    assert len(pairs) == len(cover)
    return pairs, sorted(cover)


def statistics(name, xy, arcs, screen):
    directed = np.zeros((len(xy), len(xy)), dtype=bool)
    for (u, v), keep in arcs.items():
        directed[u, v] = keep or not screen
    adj = directed | directed.T
    _, labels = connected_components(adj, directed=False)
    sizes = np.bincount(labels)
    use = labels == sizes.argmax()
    diameter = shortest_path(adj[np.ix_(use, use)], unweighted=True).max()
    degree = adj.sum(axis=1)
    pairs, cover = certificate(adj, xy)
    return dict(chip=name, graph="screened" if screen else "full", sites=len(xy),
                arcs=directed.sum(), links=adj.sum()//2,
                component_sizes=" ".join(map(str, sorted(sizes, reverse=True))),
                largest_diameter=int(diameter), isolated=" ".join(map(str, np.flatnonzero(degree == 0))),
                **{f"degree_{d}": np.sum(degree == d) for d in range(int(degree.max())+1)},
                max_pairs=len(pairs), matching=" ".join(f"{u}-{v}" for u, v in pairs.items()),
                cover=" ".join(map(str, cover)))


def draw(name, xy, errors, arcs, gate):
    pos = xy * np.array([1, -1])
    xmin, ymin = pos.min(axis=0) - .44
    xmax, ymax = pos.max(axis=0) + .44
    width, height = (xmax-xmin)*.58, (ymax-ymin)*.58
    fig = plt.figure(figsize=(width, height + .89))
    ax = fig.add_axes([0, .89/(height+.89), 1, height/(height+.89)])
    ax.set(xlim=(xmin, xmax), ylim=(ymin, ymax), aspect="equal")
    ax.axis("off")
    # One shaft per physical coupler. CZ is listed in both orders.
    links = defaultdict(list)
    for pair in arcs:
        links[tuple(sorted(pair))].append(pair)
    for orders in links.values():
        u, v = orders[0]
        assert len(orders) == (1 if gate == "ecr" else 2)
        assert len({arcs[o] for o in orders}) == 1
        delta = pos[v] - pos[u]
        assert delta @ delta == 1
        good = arcs[u, v]
        color = DARK if good else RUST
        # Leave a gap before each disk so arrowheads remain visible in print.
        a, b = pos[u] + .328*delta, pos[v] - .328*delta
        if gate == "ecr":
            ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=12,
                                        shrinkA=0, shrinkB=0, color=color, lw=1.65,
                                        linestyle="-" if good else (0, (1.2, 1.6))))
        else:
            ax.plot(*zip(a, b), color=color, lw=2, ls="-" if good else (0, (1.3, 1.4)))
    for q, ((x, y), r) in enumerate(zip(pos, errors)):
        c = np.searchsorted(LIMITS, r, side="right")
        ax.add_patch(Circle((x, y), .315, facecolor=PALETTE[c],
                            edgecolor=TEAL if c < 2 else RUST, lw=1))
        ax.text(x, y, str(q), ha="center", va="center", fontsize=10.5, weight="bold",
                color="white" if c == 3 else DARK)
    key = fig.add_axes([0, 0, 1, .85/(height+.89)])
    key.set(xlim=(0, 1), ylim=(0, 1))
    key.axis("off")
    key.plot([0, 1], [.94, .94], color="#ccd9da", lw=1)
    key.text(.01, .64, "Readout error", fontsize=11, weight="bold", va="center")
    for i, label in enumerate(["below 2%", "2 to <5%", "5 to <25%", "25% or more"]):
        x = .228 + .196*i
        key.scatter(x, .64, c=PALETTE[i], s=127, edgecolors=TEAL if i < 2 else RUST)
        key.text(x+.022, .64, label, fontsize=10.5, va="center")
    key.text(.01, .21, name.title(), fontsize=11, weight="bold", va="center")
    key.text(.215, .21, "ECR arrow follows operand order" if gate == "ecr" else
             "CZ supports both operand orders", fontsize=10.5, va="center")
    for x, color, style, label in [(.625, DARK, "-", "Kept"), (.78, RUST, "--", "Excluded")]:
        key.plot([x, x+.047], [.21, .21], lw=2.2, color=color, ls=style)
        key.text(x+.06, .21, label, fontsize=10.5, va="center", color=color)
    with plt.rc_context({"svg.fonttype": "none", "svg.hashsalt": "identity"}):
        for suffix in ("pdf", "svg", "png"):
            fig.savefig(FIG / f"{name}_connectivity.{suffix}", dpi=240)
    plt.close(fig)


def run():
    records = []
    for name in ("sherbrooke", "torino"):
        nodes = sorted((r for r in read("chip_nodes") if r["chip"] == name),
                       key=lambda r: int(r["site"]))
        assert [int(r["site"]) for r in nodes] == list(range(len(nodes)))
        xy = np.array([[int(r["x"]), int(r["y"])] for r in nodes])
        assert len(np.unique(xy, axis=0)) == len(nodes)
        errors = np.array([float(r["readout"]) for r in nodes])
        edges = [r for r in read("chip_edges") if r["chip"] == name]
        gate, = {r["gate"] for r in edges}
        arcs = {}
        for r in edges:
            u, v = int(r["src"]), int(r["dst"])
            keep = float(r["error"]) < .15 and max(errors[u], errors[v]) < .25
            assert (u, v) not in arcs and keep == (r["eligible"] == "True")
            arcs[u, v] = keep
        for screen in (False, True):
            records.append(statistics(name, xy, arcs, screen))
        for r in read("chip_paths") + read("pair_paths"):
            if r["chip"] == name:
                path = list(map(int, (r.get("path") or r["sites"]).split("-")))
                assert len(path) == len(set(path))
                assert all(arcs.get((u, v)) or arcs.get((v, u)) for u, v in zip(path, path[1:]))
        draw(name, xy, errors, arcs, gate)
    write_csv("connectivity.csv", records)


if __name__ == "__main__":
    run()
