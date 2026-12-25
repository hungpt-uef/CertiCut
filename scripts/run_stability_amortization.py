"""Phase 4: does the scale-invariant stability certificate (Proposition 1) save work in practice?

Setting. A variational QAOA loop (COBYLA) proposes a new angle vector at every function
evaluation. If each evaluation is executed with circuit cutting, the cut placement must be
re-optimized for the new angles, because the independent-QPD weights
    w_e(gamma) = sum_l 2 ln(1 + 2 |sin(2 gamma_l w_e^graph)|)
(native RZZ(2 gamma w) gates, Qiskit convention) change non-uniformly with gamma.

Policies compared on the same trajectory (all iterates of one COBYLA run):
  * resolve  : solve the balanced K=2 MIP at every iterate (baseline);
  * cert     : keep an anchor b (MIP optimum + margin m_b from a second, no-good MIP);
               for a new iterate a, accept the anchor placement if
               kappa = eta_{a->b} / m_b < 1 (Proposition 1(2): A_a subset of A_b),
               otherwise re-anchor (two MIPs);
  * cert_raw : the same with the unscaled distance ||w_b - w_a||_1 instead of eta.
Every certified step is checked against the resolve optimum (must never fail).
All times include the margin MIPs.

Trajectories: exact statevector COBYLA for n in {16, 20, 24}, up to --maxiter evaluations
(default 1000); each run records whether COBYLA met its own convergence test. n = 28 is only
run with --exact-28 (28-qubit statevector, several hours); angles are never transferred
from a smaller graph.

Outputs: results/stability/amortization.json, AMORTIZATION_REPORT.md, fig_amortization.{pdf,png}.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from certicut.circuits.racf_natural import random_regular_weighted_graph  # noqa: E402

OUT_DIR = ROOT / "results" / "stability"
TOL = 1e-9


# ----------------------------------------------------------------------------- simulation
def _cost_diagonals(n: int, edges: list[tuple[int, int, float]]) -> tuple[np.ndarray, np.ndarray]:
    idx = np.arange(2**n, dtype=np.int64)
    zz = np.zeros(2**n)
    cut = np.zeros(2**n)
    for u, v, w in edges:
        diff = ((idx >> u) ^ (idx >> v)) & 1
        zz += w * (1.0 - 2.0 * diff)
        cut += w * diff
    return zz, cut


_MIX_GROUP = 4  # qubits mixed per BLAS call


def _apply_rx_all_reference(psi: np.ndarray, n: int, beta: float) -> np.ndarray:
    """Qubit-by-qubit RX(2 beta) on every qubit; slow reference used only to test the fast path."""
    c, s = math.cos(beta), -1j * math.sin(beta)
    t = psi.reshape([2] * n)
    for q in range(n):
        ax = n - 1 - q
        a = np.take(t, 0, axis=ax)
        b = np.take(t, 1, axis=ax)
        t = np.stack([c * a + s * b, s * a + c * b], axis=ax)
    return t.reshape(-1)


def _apply_rx_all(psi: np.ndarray, n: int, beta: float) -> np.ndarray:
    """RX(2 beta) on every qubit, applied to groups of _MIX_GROUP adjacent bits with one matmul each."""
    rx = np.array([[math.cos(beta), -1j * math.sin(beta)], [-1j * math.sin(beta), math.cos(beta)]])
    mats: dict[int, np.ndarray] = {}
    lo = 0
    while lo < n:
        k = min(_MIX_GROUP, n - lo)
        if k not in mats:
            m = np.ones((1, 1), dtype=np.complex128)
            for _ in range(k):
                m = np.kron(m, rx)
            mats[k] = m
        psi = np.matmul(mats[k], psi.reshape(2 ** (n - lo - k), 2**k, 2**lo)).reshape(-1)
        lo += k
    return psi


def qaoa_expectation(n: int, zz: np.ndarray, cut: np.ndarray, gammas, betas) -> float:
    psi = np.full(2**n, 2 ** (-n / 2), dtype=np.complex128)
    for g, b in zip(gammas, betas):
        psi = psi * np.exp(-1j * g * zz)  # prod_e RZZ(2 g w_e) = exp(-i g sum_e w_e Z Z)
        psi = _apply_rx_all(psi, n, b)  # RX(2 b) on every qubit
    return float(np.dot(np.abs(psi) ** 2, cut))


def cobyla_trajectory(n: int, p: int, edges, maxiter: int) -> dict[str, Any]:
    from scipy.optimize import minimize

    zz, cut = _cost_diagonals(n, edges)
    traj: list[list[float]] = []

    def f(x: np.ndarray) -> float:
        traj.append([float(v) for v in x])
        return -qaoa_expectation(n, zz, cut, x[:p], x[p:])

    x0 = np.concatenate([0.4 * np.arange(1, p + 1) / p, 0.4 * (1 - np.arange(1, p + 1) / (p + 1))])
    t0 = time.perf_counter()
    res = minimize(f, x0, method="COBYLA", options={"maxiter": maxiter, "rhobeg": 0.2})
    return {
        "trajectory": traj,
        "final_ratio": float(-res.fun / cut.max()),
        "num_evals": len(traj),
        "converged": bool(res.success),
        "optimizer_message": str(res.message),
        "sim_time_s": time.perf_counter() - t0,
    }


# ----------------------------------------------------------------------------- weights / MIP
def edge_log_weights(edges, gammas) -> np.ndarray:
    w = np.array([e[2] for e in edges])
    out = np.zeros(len(edges))
    for g in gammas:
        out += 2.0 * np.log1p(2.0 * np.abs(np.sin(2.0 * g * w)))
    return out


class BalancedBipartitionMIP:
    """min sum_e w_e z_e, |S| = n/2, qubit 0 fixed outside S; optional no-good cuts on x."""

    def __init__(self, n: int, edges):
        self.n, self.edges = n, [(u, v) for u, v, _ in edges]

    def solve(self, w: np.ndarray, exclude: list[tuple[int, ...]] = ()) -> tuple[float, tuple[int, ...], float]:
        from pyscipopt import Model, quicksum

        t0 = time.perf_counter()
        m = Model()
        m.hideOutput()
        m.setParam("numerics/feastol", 1e-10)
        x = [m.addVar(vtype="B") for _ in range(self.n)]
        z = [m.addVar(vtype="B") for _ in self.edges]
        m.addCons(x[0] == 0)
        m.addCons(quicksum(x) == self.n // 2)
        for k, (u, v) in enumerate(self.edges):
            m.addCons(z[k] >= x[u] - x[v])
            m.addCons(z[k] >= x[v] - x[u])
            m.addCons(z[k] <= x[u] + x[v])
            m.addCons(z[k] <= 2 - x[u] - x[v])
        for sol in exclude:
            m.addCons(quicksum(1 - x[i] if sol[i] else x[i] for i in range(self.n)) >= 1)
        m.setObjective(quicksum(float(w[k]) * z[k] for k in range(len(self.edges))), "minimize")
        m.optimize()
        sol = tuple(int(round(m.getVal(v))) for v in x)
        return float(m.getObjVal()), sol, time.perf_counter() - t0

    def cut_cost(self, w: np.ndarray, sol: tuple[int, ...]) -> float:
        return float(sum(w[k] for k, (u, v) in enumerate(self.edges) if sol[u] != sol[v]))


def anchor(mip: BalancedBipartitionMIP, w: np.ndarray) -> dict[str, Any]:
    """Optimum, full optimal set (via no-goods), and margin m_b."""
    j_star, sol, t = mip.solve(w)
    opt = [sol]
    total = t
    while True:
        j2, s2, t2 = mip.solve(w, exclude=opt)
        total += t2
        if j2 <= j_star + TOL:
            opt.append(s2)
            continue
        return {"J": j_star, "optima": opt, "margin": j2 - j_star, "time_s": total}


def eta(w_target: np.ndarray, w_source: np.ndarray) -> float:
    """inf_{beta>0} ||w_target - beta w_source||_1 via weighted median (exact, piecewise-linear convex)."""
    mask = w_source > 0
    if not mask.any():
        return float(np.abs(w_target).sum())
    ratios = w_target[mask] / w_source[mask]
    order = np.argsort(ratios)
    r, ws = ratios[order], w_source[mask][order]
    cum = np.cumsum(ws)
    beta = float(r[np.searchsorted(cum, cum[-1] / 2.0)])
    best = float(np.abs(w_target - beta * w_source).sum())
    return min(best, float(np.abs(w_target).sum()))


def replay(mip: BalancedBipartitionMIP, edges, traj: list[list[float]], p: int) -> dict[str, Any]:
    ws = [edge_log_weights(edges, x[:p]) for x in traj]
    # baseline: resolve every step
    resolve_time, opt_J = 0.0, []
    for w in ws:
        j, _sol, t = mip.solve(w)
        resolve_time += t
        opt_J.append(j)
    out: dict[str, Any] = {"steps": len(ws), "resolve_time_s": resolve_time}
    for name, dist in (("cert", lambda wa, wb: eta(wb, wa)), ("cert_raw", lambda wa, wb: float(np.abs(wb - wa).sum()))):
        t_total, certified, anchors, failures = 0.0, 0, 0, 0
        anc = None
        trace = []
        for t_idx, w in enumerate(ws):
            ok = False
            if anc is not None:
                t0 = time.perf_counter()
                kappa = dist(w, anc["w"]) / anc["margin"] if anc["margin"] > 0 else math.inf
                t_total += time.perf_counter() - t0
                ok = kappa < 1.0
            if ok:
                certified += 1
                # validation (not timed): the best anchor optimum must be optimal for this iterate
                if min(mip.cut_cost(w, sol) for sol in anc["optima"]) > opt_J[t_idx] + 1e-7:
                    failures += 1
                trace.append(1)
            else:
                a = anchor(mip, w)
                t_total += a["time_s"]
                anc = {**a, "w": w}
                anchors += 1
                trace.append(0)
        out[name] = {
            "time_s": t_total, "certified_steps": certified, "anchors": anchors,
            "validation_failures": failures, "speedup": resolve_time / t_total if t_total > 0 else None,
            "trace": trace,
        }
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--maxiter", type=int, default=1000,
                    help="COBYLA evaluation limit; the paper reports how many runs reached it")
    ap.add_argument("--sizes", type=int, nargs="*", default=None, help="override the exact-trajectory sizes")
    ap.add_argument("--exact-28", action="store_true",
                    help="optimize the n=28 angles on the 28-qubit statevector instead of transferring n=24 angles")
    ap.add_argument("--out", type=str, default=None, help="output directory (default results/stability)")
    ap.add_argument("--figure-only", action="store_true",
                    help="redraw the figure from the stored amortization.json without rerunning")
    args = ap.parse_args()
    global OUT_DIR
    if args.out:
        OUT_DIR = Path(args.out)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    if args.figure_only:
        make_figure(json.loads((OUT_DIR / "amortization.json").read_text(encoding="utf-8")))
        return
    sizes = tuple(args.sizes) if args.sizes is not None else ((16,) if args.quick else (16, 20, 24))
    ps = (2,) if args.quick else (2, 3)
    runs = []
    trajectories: dict[tuple[int, int], dict[str, Any]] = {}
    for n in sizes:
        edges = random_regular_weighted_graph(n, 3, seed=n)
        mip = BalancedBipartitionMIP(n, edges)
        for p in ps:
            tr = cobyla_trajectory(n, p, edges, args.maxiter)
            trajectories[(n, p)] = tr
            rep = replay(mip, edges, tr["trajectory"], p)
            runs.append({"n": n, "p": p, "trajectory_source": "exact COBYLA", "final_approx_ratio": tr["final_ratio"],
                         "num_evals": tr["num_evals"], "converged": tr["converged"], "sim_time_s": tr["sim_time_s"], **rep})
            print(_line(runs[-1]), flush=True)
    if args.exact_28:
        n = 28
        edges = random_regular_weighted_graph(n, 3, seed=n)
        mip = BalancedBipartitionMIP(n, edges)
        for p in ps:
            tr = cobyla_trajectory(n, p, edges, args.maxiter)
            rep = replay(mip, edges, tr["trajectory"], p)
            runs.append({"n": n, "p": p, "trajectory_source": "exact COBYLA", "final_approx_ratio": tr["final_ratio"],
                         "num_evals": tr["num_evals"], "converged": tr["converged"], "sim_time_s": tr["sim_time_s"], **rep})
            print(_line(runs[-1]), flush=True)
    data = {"protocol": {"graph": "random 3-regular, w~U[0.5,1.5], seed=n", "K": 2, "capacity": "balanced n/2",
                         "optimizer": "COBYLA rhobeg=0.2", "maxiter": args.maxiter, "tie_tol": TOL}, "runs": runs}
    (OUT_DIR / "amortization.json").write_text(json.dumps(data, indent=2), encoding="utf-8")
    write_report(data)
    make_figure(data)
    print("saved", OUT_DIR)


def _line(r: dict[str, Any]) -> str:
    c, cr = r["cert"], r["cert_raw"]
    return (f"n={r['n']:>2} p={r['p']} steps={r['steps']:>3} | cert {c['certified_steps']:>3} certified, "
            f"{c['anchors']:>2} anchors, speedup {c['speedup']:.2f}x, fail {c['validation_failures']} | "
            f"raw {cr['certified_steps']:>3} certified, speedup {cr['speedup']:.2f}x")


def write_report(data: dict[str, Any]) -> None:
    L = ["# Phase 4: stability-certificate amortization on QAOA angle trajectories", "",
         "Generated by `scripts/run_stability_amortization.py`. Times include the margin (no-good) MIPs at every anchor.",
         "Validation: every certified step was checked against a fresh MIP optimum.", "",
         "| n | p | trajectory | steps | certified (scale-inv.) | anchors | speedup | certified (raw ℓ1) | speedup (raw) | failures |",
         "|---|---|---|---|---|---|---|---|---|---|"]
    for r in data["runs"]:
        c, cr = r["cert"], r["cert_raw"]
        L.append(f"| {r['n']} | {r['p']} | {r['trajectory_source']} | {r['steps']} | {c['certified_steps']} "
                 f"({100 * c['certified_steps'] / r['steps']:.0f}%) | {c['anchors']} | {c['speedup']:.2f}× | "
                 f"{cr['certified_steps']} ({100 * cr['certified_steps'] / r['steps']:.0f}%) | {cr['speedup']:.2f}× | "
                 f"{c['validation_failures'] + cr['validation_failures']} |")
    sp = [r["cert"]["speedup"] for r in data["runs"]]
    L += ["", f"Median speedup (scale-invariant certificate): {float(np.median(sp)):.2f}×; "
          f"range {min(sp):.2f}×–{max(sp):.2f}×.",
          "Decision rule from the revision plan: if the benefit is below 2×, Proposition 1 is presented as an "
          "auxiliary tool and removed from the abstract."]
    (OUT_DIR / "AMORTIZATION_REPORT.md").write_text("\n".join(L) + "\n", encoding="utf-8")


def make_figure(data: dict[str, Any]) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                         "legend.fontsize": 7, "font.family": "serif", "mathtext.fontset": "cm"})
    runs = data["runs"]
    # Single-column IEEE figure (3.5 in wide): two stacked panels sharing the x axis.
    fig, axes = plt.subplots(2, 1, figsize=(3.5, 3.3), sharex=True)
    labels = [f"{r['n']}/{r['p']}" + ("$^\\dagger$" if "transferred" in r["trajectory_source"] else "")
              for r in runs]
    x = np.arange(len(runs))
    frac = [100 * r["cert"]["certified_steps"] / r["steps"] for r in runs]
    frac_raw = [100 * r["cert_raw"]["certified_steps"] / r["steps"] for r in runs]
    axes[0].bar(x - 0.2, frac, 0.4, label=r"scale-invariant $\eta$", color="#2a6f97")
    axes[0].bar(x + 0.2, frac_raw, 0.4, label=r"raw $\ell_1$", color="#c9a227")
    axes[0].set_ylabel("certified steps (%)")
    axes[0].set_ylim(0, 100)
    axes[0].legend(frameon=False, ncol=2, loc="lower center", bbox_to_anchor=(0.5, 1.0))
    sp = [r["cert"]["speedup"] for r in runs]
    sp_raw = [r["cert_raw"]["speedup"] for r in runs]
    axes[1].bar(x - 0.2, sp, 0.4, color="#2a6f97")
    axes[1].bar(x + 0.2, sp_raw, 0.4, color="#c9a227")
    axes[1].axhline(1.0, color="k", lw=0.8)
    axes[1].axhline(2.0, color="k", lw=0.6, ls="--")
    axes[1].set_ylabel(r"speedup ($\times$)")
    axes[1].set_yscale("log")
    axes[1].set_ylim(0.5, 80)
    axes[1].set_yticks([0.5, 1, 2, 5, 10, 20, 50], ["0.5", "1", "2", "5", "10", "20", "50"])
    axes[1].minorticks_off()
    axes[1].set_xticks(x, labels)
    axes[1].set_xlabel(r"$n$ / $p$")
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(pad=0.3, h_pad=0.6)
    for ext in ("pdf", "png"):
        fig.savefig(OUT_DIR / f"fig_amortization.{ext}", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    main()
