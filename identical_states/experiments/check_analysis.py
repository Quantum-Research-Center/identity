"""Reproduce the analytical checks for routing, shadow moments and distance bounds."""
from math import floor, log, sqrt

from scipy.linalg import null_space
from plot import read, plt, np, TEAL, RUST, BLUE, DARK
from plot_scaling import save
from circuits import build, swap_sign
from hardware import Hardware, PROFILES
from paired import settings
from scale_global import tail
from simulate import write_csv
from statistics_test import radius

ALPHA, BETA = .05, .10


def ghz():
    readout = {(r["chip"], r["site"]): float(r["readout"]) for r in read("chip_nodes")}
    plans = []
    for r in read("ghz_scaling"):
        if int(r["budget"]) != 3780:
            continue  # one row per chip, path, size, layout, method and profile
        n = int(r["n"])
        pos, neg = float(r["plus"]), float(r["minus"])
        visibility = abs(pos-neg)
        gap = .30 * visibility
        np.testing.assert_allclose(gap, float(r["contrast"]), atol=1e-12)
        if r["profile"] == "readout":
            est = np.prod([1-2*readout[r["chip"], q] for q in r["measured"].split("-")])
            np.testing.assert_allclose(visibility, abs(est), atol=1e-12)
        if r["profile"] == "twoq" and r["order"] == "chain":
            gates = (n-1) * (1 if r["method"] == "parity" else 2)
            assert gates == int(r["gates"]) == int(r["minus_gates"])
            np.testing.assert_allclose(visibility, .98**gates, atol=1e-12)
        # Spend alpha on the test, beta on missing a change under one replacement.
        assert gap > 0
        m = 1 + floor(4*(sqrt(log(6/ALPHA))+sqrt(log(6/BETA)))**2/gap**2)
        assert gap > radius(3, m, ALPHA) + radius(3, m, BETA)
        a, b = .85*pos+.15*neg, .70*pos+.30*neg
        robust = tail(m, a, b, radius(3, m, ALPHA))**3
        assert robust >= 1-BETA-1e-10
        plans.append(dict(**{k:r[k] for k in ("chip","placement","n","order","method","profile")},
                          visibility=visibility, gap=gap, alpha=ALPHA, beta=BETA,
                          sufficient_executions=6*m, exact_masked_power=robust))
    write_csv("ghz_budgets.csv", plans)
    print("Validated", len(plans), "GHZ plans against binomial tails.")


def paired_bounds():
    """Use exactly the original five-site compiler and ordered input assignments."""
    device = Hardware()
    basis = null_space(np.ones((1, 4)))
    change = np.array([.05, -.15, .05, .05])
    rows = []
    for setting in settings():
        matrices = {p:np.empty((4, 4)) for p in PROFILES}
        for i, j in np.ndindex(4, 4):
            laws, _ = device.probabilities(build(setting, i, j), setting.layout)
            for profile, probs in laws.items():
                matrices[profile][i, j] = probs @ swap_sign()
        np.testing.assert_allclose(matrices["ideal"], np.eye(4), atol=1e-11)
        for profile, matrix in matrices.items():
            sym = (matrix + matrix.T)/2
            eig = np.linalg.eigvalsh(basis.T @ sym @ basis)
            score = change @ sym @ change / 2
            assert eig[0] > 0 and eig[0]*.015-1e-12 <= score <= eig[-1]*.015+1e-12
            rows.append(dict(block=setting.block, sites="-".join(map(str, setting.layout)),
                             profile=profile, minimum=eig[0], middle=eig[1], maximum=eig[2],
                             example_gap=score,
                             **{f"S{i}{j}": matrix[i, j] for i, j in np.ndindex(4, 4)}))
    write_csv("paired_spectrum.csv", rows)
    print("Verified the quadratic form on", len(rows), "route/profile combinations.")


def overlap():
    raw = read("overlap_scaling") + read("routing_control")
    key = lambda r: (r["chip"], r["placement"], int(r["n"]), r["profile"], r["protocol"])
    data = {key(r):r for r in raw}
    assert len(data) == len(raw) == 2*3*5*4*4
    for (chip, rank, n, model, method), row in data.items():
        if method == "shadows":
            if model == "ideal":
                c = 2*.25**(1/n)-1
                a = 2*((1+c/2)**n-.25**2)
                b = (7+c/2)**n-2*(1+c/2)**n+.25**2
                np.testing.assert_allclose([float(row[k]) for k in ("mean","leading","interaction")],
                                           [.25, a, b], atol=1e-11)
        else:
            shadow = data[chip, rank, n, model, "shadows"]
            def difference(k, exponent=1):
                return float(row[k])**exponent-float(shadow[k])**exponent
            B, A, b = difference("bias", 2), difference("leading"), float(shadow["interaction"])
            M = 10000
            np.testing.assert_allclose(difference("rmse_10000", 2), B+A/M-b/M**2, atol=1e-12)
            for field in ("crossing_1", "crossing_2"):
                if row[field]:
                    x = float(row[field])
                    np.testing.assert_allclose(B+A/x-b/x**2, 0, atol=1e-12)
        if method == "interleaved":
            assert int(row["swaps"]) == n*(n-1)//2
            assert int(row["gates"]) == n+3*n*(n-1)//2
            assert row["initial"] == data[chip, rank, n, model, "routed"]["initial"]
    pairs = [(k, float(r["rmse_10000"]), float(data[(*k[:-1],"routed")]["rmse_10000"]))
             for k,r in data.items() if k[-1]=="interleaved" and k[2]>1 and k[3]=="snapshot"]
    print("Interleaving improved", sum(x < y for k,x,y in pairs), "of", len(pairs),
          "comparisons. Exceptions:", [k[:3] for k,x,y in pairs if x >= y])
    fig, axes = plt.subplots(1, 2, figsize=(6.47, 2.26), sharey=True)
    fig.subplots_adjust(left=.09, right=.985, bottom=.31, top=.85, wspace=.12)
    for ax, chip in zip(axes, ("sherbrooke","torino")):
        ax.set_title(chip.title(), fontsize=10)
        ax.set(xticks=range(1, 6), yticks=[0,.02,.04,.06,.08], ylim=(0,.095),
               xlabel="Qubits per register")
        ax.tick_params(length=0)
        ax.grid(axis="y", color="#d8e4e9", lw=.7)
        for method, label, color, point in [
                ("routed","Basic routing",RUST,"o"), ("interleaved","Interleaved",TEAL,"s"),
                ("adjacent","Adjacent at start",BLUE,"^"), ("shadows","Shadows",DARK,"D")]:
            y = [float(data[chip, "low", n, "snapshot", method]["rmse_10000"]) for n in range(1,6)]
            ax.plot(range(1,6), y, marker=point, label=label, markersize=3.7, color=color,
                    linestyle="--" if method=="shadows" else "-", lw=1.45)
    axes[0].set_ylabel("Overlap RMSE")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", frameon=False, ncol=4)
    save(fig, "routing_control")


if __name__ == "__main__":
    overlap()
    ghz()
    paired_bounds()
