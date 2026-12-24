"""Numerical search for cheaper cuts with one round of adaptive measurements, as in the chain cut (Proposition 3).

Class searched: on each side one unitary, then single-qubit computational-basis measurements in which
earlier outcomes choose the next qubit, a sign per outcome, and a second unitary that does not depend on
the outcomes. There is no ancilla, no reset and no gate conditioned on an outcome. All settings may be
drawn at random, jointly for the two sides.

The gate commutes with U + 1 on each side, so every operation can be averaged over these unitaries. What
is left of a signed instrument with Kraus operators K_i is 7 real numbers per side (``coordinates``), and
the smallest 1-norm is a linear program over products of such vectors. It is solved by column generation.
The pricing problem is not convex and is searched from many random starts, so

* every reported 1-norm belongs to an explicit cut (an upper bound). ``channel_error`` rebuilds its full
  channel from the unitaries, averages over a finite 2-design, and compares it with the gate;
* finding nothing cheaper is numerical evidence and not a proof. ``longest_gap`` is the
  largest number of random starts that passed without a violation before one was found after all. It
  shows how many starts are needed before their silence means something.

For CCZ the dual optimum has a closed form with value (22 + sqrt(97)) / 9, the 1-norm of the chain cut.
The appendix of the paper proves that it is feasible, so the chain cut of CCZ is optimal in the class;
``tests/test_ccz_optimality_proof.py`` checks the steps. ``check_dual`` is a separate numerical check that
maximises it over the class from random starts.

Outputs: results/racf/chain_cut_optimality.json.
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path
from typing import Any

os.environ.setdefault("OMP_NUM_THREADS", "1")

import numpy as np  # noqa: E402
from scipy.optimize import linprog  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from certicut.costs.chain_cut import chain_cut_gamma  # noqa: E402
from certicut.qiskit_bridge.zx_cut import _embed, _weyl_operators, chain_cut_terms, qudit_two_design  # noqa: E402

OUT_JSON = ROOT / "results" / "racf" / "chain_cut_optimality.json"
CASES = ((2, 1, 1.0), (2, 1, 0.9), (2, 1, 0.75), (2, 1, 0.5), (2, 1, 0.25), (3, 1, 1.0), (2, 2, 1.0))  # m, n, alpha/pi
SEEDS = 2
RANDOM_COLUMNS = 300
EMPTY_ROUNDS = 4  # rounds of 160 starts without a violation before the search stops
TOLERANCE = 1e-6  # a column is added if it violates the dual constraint by more than this

Config = tuple[tuple[int, int], ...]  # (rank, sign) of every measurement outcome


def coordinates(k: np.ndarray, other: np.ndarray | None = None) -> np.ndarray:
    """What the average over U + 1 leaves of rho -> K rho K'^+ (last basis state = all ones)."""
    other = k if other is None else other
    f = lambda a, b: np.sum(a * b.conj())  # noqa: E731
    t, t2, q, q2 = np.trace(k[:-1, :-1]), np.conj(np.trace(other[:-1, :-1])), k[-1, -1], np.conj(other[-1, -1])
    return np.array([f(k[:-1, :-1], other[:-1, :-1]), f(k[:-1, -1], other[:-1, -1]), f(k[-1, :-1], other[-1, :-1]),
                     q * q2, t * t2, (t * q2 + t2 * q) / 2, (t * q2 - t2 * q) / 2j])


def configurations(k: int) -> list[Config]:
    """Ranks of all adaptive measurements of k qubits with all signs, up to one overall sign."""
    trees = {(1,)}
    for level in range(1, k + 1):
        trees = {(2**level,)} | {tuple(sorted(a + b, reverse=True)) for a in trees for b in trees}
    out: set[Config] = set()
    for ranks in trees:
        for signs in itertools.product((1, -1), repeat=len(ranks)):
            config = tuple(sorted(zip(ranks, signs), reverse=True))
            if tuple(sorted(((r, -s) for r, s in config), reverse=True)) not in out:
                out.add(config)
    return sorted(out, reverse=True)


def outcomes(config: Config) -> list[tuple[slice, int]]:
    edges = np.cumsum([0] + [rank for rank, _ in config])
    return [(slice(a, b), sign) for a, b, (_, sign) in zip(edges, edges[1:], config)]


def instrument(first: np.ndarray, second: np.ndarray, parts: list[tuple[slice, int]]) -> np.ndarray:
    return sum(sign * coordinates(second[:, s] @ first[s]).real for s, sign in parts)


def _gradient(k: np.ndarray, f: np.ndarray) -> np.ndarray:
    out, t, q, c = np.zeros_like(k), np.trace(k[:-1, :-1]), k[-1, -1], (f[5] - 1j * f[6]) / 2
    out[:-1, :-1], out[:-1, -1], out[-1, :-1] = f[0] * k[:-1, :-1], f[1] * k[:-1, -1], f[2] * k[-1, :-1]
    i = np.arange(len(k) - 1)
    out[i, i] += f[4] * t + np.conj(c) * q
    out[-1, -1] = f[3] * q + c * t
    return out


def _polar(x: np.ndarray) -> np.ndarray:
    u, _, v = np.linalg.svd(x)
    return u @ v


def ascend(first, second, parts, f: np.ndarray, steps: int):
    """Raise f . instrument(first, second) by shifted polar steps on the two unitaries."""
    d = len(first)
    shift = 0.7 * (np.abs(f[:4]).max() + abs(f[4]) * (d - 1) + math.hypot(f[5], f[6]) * math.sqrt(d))
    for _ in range(steps):
        g = np.zeros((d, d), complex)
        for s, sign in parts:
            g[:, s] = sign * _gradient(second[:, s] @ first[s], f) @ first[s].conj().T
        second = _polar(g + shift * second)
        g = np.zeros((d, d), complex)
        for s, sign in parts:
            g[s] = sign * second[:, s].conj().T @ _gradient(second[:, s] @ first[s], f)
        first = _polar(g + shift * first)
    return first, second


class Search:
    def __init__(self, m: int, n: int, seed: int) -> None:
        self.dims = 2**m, 2**n
        self.configs = [[(c, outcomes(c)) for c in configurations(k)] for k in (m, n)]
        self.rng = np.random.default_rng(seed)

    def unitary(self, d: int) -> np.ndarray:
        return _polar(self.rng.normal(size=(d, d)) + 1j * self.rng.normal(size=(d, d)))

    def maximise(self, dual: np.ndarray, a_parts, b_parts, rounds: int = 32, start=None):
        """Local maximum of |x^T dual y| over the operations x, y with the given outcomes."""
        a, b = start or tuple((self.unitary(d), self.unitary(d)) for d in self.dims)
        sign = self.rng.choice((1.0, -1.0))
        for step in range(rounds):
            if step == 12 and sign * instrument(*a, a_parts) @ dual @ instrument(*b, b_parts) < 0.9:
                break
            a = ascend(*a, a_parts, sign * dual @ instrument(*b, b_parts), 4)
            b = ascend(*b, b_parts, sign * dual.T @ instrument(*a, a_parts), 4)
        x, y = instrument(*a, a_parts), instrument(*b, b_parts)
        return float(sign * x @ dual @ y), x, y, (a, b)


def gate_moments(alpha: float, m: int, n: int) -> np.ndarray:
    """The gate as I x I + (e^{i alpha} - 1) Q x Q in the coordinates of both sides."""
    ops = [[np.eye(2**k, dtype=complex), np.diag([0.0] * (2**k - 1) + [1.0 + 0j])] for k in (m, n)]
    g = [1.0, np.exp(1j * alpha) - 1.0]
    total = sum(g[i] * np.conj(g[j]) * np.outer(coordinates(ops[0][i], ops[0][j]), coordinates(ops[1][i], ops[1][j]))
                for i in (0, 1) for j in (0, 1))
    assert np.abs(total.imag).max() < 1e-12
    return total.real


def chain_columns(alpha: float, m: int, n: int) -> tuple[np.ndarray, list[np.ndarray]]:
    def vector(op: tuple, k: int) -> np.ndarray:
        d = 2**k
        phase = np.diag([1.0] * (d - 1) + [np.exp(1j * op[1])])
        if op[0] == "weyl":
            return np.mean([coordinates(phase @ _embed(w, s)).real for w in _weyl_operators(d - 1)[1:] for s in (1, -1)], 0)
        if op[0] == "phase":
            return coordinates(phase).real
        ranks = tuple((2**j, 1) for j in reversed(range(k))) + ((1, -1),)
        return instrument(np.eye(d, dtype=complex), np.eye(d, dtype=complex), outcomes(ranks))

    terms = chain_cut_terms(alpha, m, n)
    return np.array([t.coefficient for t in terms]), [np.outer(vector(t.a_op, m), vector(t.b_op, n)).ravel() for t in terms]


@lru_cache(maxsize=None)
def conjugations(k: int) -> np.ndarray:
    """V = e^{i t} U + 1 for U in a 2-design and three phases t, enough to average K x K*."""
    return np.array([_embed(np.exp(2j * np.pi * t / 3) * u, 1.0) for u in qudit_two_design(2**k - 1) for t in range(3)])


def twirled(ops: tuple[np.ndarray, np.ndarray], parts: list[tuple[slice, int]]) -> np.ndarray:
    """Full superoperator (row-major vec) of an operation, averaged over U + 1."""
    d = len(ops[0])
    v = conjugations(int(math.log2(d)))
    total = np.zeros((d * d, d * d), dtype=complex)
    for s, sign in parts:
        kraus = np.matmul(v.conj().transpose(0, 2, 1), np.matmul(ops[1][:, s] @ ops[0][s], v)).reshape(len(v), -1)
        total += sign * kraus.T @ kraus.conj() / len(v)
    return total.reshape(d, d, d, d).transpose(0, 2, 1, 3).reshape(d * d, d * d)


def chain_channel(alpha: float, m: int, n: int, index: int) -> np.ndarray:
    """Full superoperator of one term of the chain cut."""
    def side(op: tuple, k: int) -> np.ndarray:
        d = 2**k
        phase = np.diag([1.0] * (d - 1) + [np.exp(1j * op[1])])
        local = np.kron(phase, phase.conj())
        if op[0] == "phase":
            return local
        if op[0] == "weyl":
            return local @ np.mean([np.kron(v, v.conj()) for w in _weyl_operators(d - 1)[1:] for s in (1, -1)
                                    for v in [_embed(w, s)]], axis=0)
        ranks = tuple((2**j, 1) for j in reversed(range(k))) + ((1, -1),)
        return local @ twirled((np.eye(d, dtype=complex),) * 2, outcomes(ranks))

    term = chain_cut_terms(alpha, m, n)[index]
    return np.kron(side(term.a_op, m), side(term.b_op, n))


def solve_case(job: tuple[int, int, float, int, float]) -> dict[str, Any]:
    m, n, ratio, seed, limit = job
    started, alpha = time.time(), ratio * math.pi
    search, target = Search(m, n, seed), gate_moments(alpha, m, n).ravel()
    weights, columns = chain_columns(alpha, m, n)
    assert np.abs(np.array(columns).T @ weights - target).max() < 1e-9
    seeds = len(columns)
    starts: list[Any] = [None] * seeds
    configs_a, configs_b = search.configs
    for _ in range(RANDOM_COLUMNS):
        a, b = (c[search.rng.integers(len(c))][1] for c in (configs_a, configs_b))
        ops = tuple((search.unitary(d), search.unitary(d)) for d in search.dims)
        columns.append(np.outer(instrument(*ops[0], a), instrument(*ops[1], b)).ravel())
        starts.append((a, b, ops))
    empty = silent = gap = 0
    while True:
        matrix = np.array(columns).T
        res = linprog(np.ones(2 * matrix.shape[1]), A_eq=np.hstack([matrix, -matrix]), b_eq=target, bounds=(0, None), method="highs")
        if res.status:
            raise RuntimeError(res.message)
        if empty == EMPTY_ROUNDS or time.time() - started > limit:
            break
        dual, worst, added = res.eqlin.marginals.reshape(7, 7), 0.0, 0
        for trial in range(160):
            a, b = configs_a[trial % len(configs_a)][1], configs_b[search.rng.integers(len(configs_b))][1]
            start = None
            if trial % 3 == 0 and len(columns) > seeds:  # restart from an operation found earlier
                a, b, start = starts[search.rng.integers(seeds, len(columns))]
            value, x, y, end = search.maximise(dual, a, b, start=start)
            worst, silent = max(worst, value), silent + 1
            if value > 1.0 + TOLERANCE:
                gap, silent = max(gap, silent - 1), 0
                columns.append(np.outer(x, y).ravel())
                starts.append((a, b, end))
                added += 1
        empty = 0 if added else empty + 1
    count = matrix.shape[1]
    w = res.x[:count] - res.x[count:]
    used = [i for i in range(seeds, count) if abs(w[i]) > 1e-9]
    chain_part = sum(w[i] * chain_channel(alpha, m, n, i) for i in range(seeds) if abs(w[i]) > 1e-9)
    channel = chain_part + sum(w[i] * np.kron(*(twirled(ops, parts) for ops, parts in zip(starts[i][2], starts[i][:2]))) for i in used)
    exact = np.zeros_like(channel)
    phases = [[np.eye(2**k, dtype=complex), np.diag([0.0] * (2**k - 1) + [1.0 + 0j])] for k in (m, n)]
    g = [1.0, np.exp(1j * alpha) - 1.0]
    for i, j in itertools.product((0, 1), repeat=2):
        exact += g[i] * np.conj(g[j]) * np.kron(*(np.kron(p[i], p[j].conj()) for p in phases))
    return {"seed": seed, "longest_gap": gap, "channel_error": float(np.abs(channel - exact).max()),
            "m": m, "n": n, "alpha_over_pi": ratio, "chain_gamma": chain_cut_gamma(alpha, m, n), "found_gamma": float(np.abs(w).sum()),
            "moment_residual": float(np.abs(matrix @ w - target).max()), "terms": int((np.abs(w) > 1e-9).sum()),
            "last_round_max": worst, "converged": empty == EMPTY_ROUNDS, "runtime_s": time.time() - started}


def ccz_dual() -> np.ndarray:
    root = math.sqrt(97.0)
    a, d = (1 + 4 / root) / 9, 3 / root
    c = 1 - 2.5 * a
    dual = np.zeros((7, 7))
    dual[0, 5], dual[3, 5], dual[4, 5], dual[6, 6] = -(1 - c) / 3, -c, a, d
    dual[5, 0], dual[5, 3] = 1 / 6, -1 / 6
    return dual


def check_dual(job: tuple[int, float]) -> dict[str, Any]:
    seed, limit = job
    started, search, dual = time.time(), Search(2, 1, 10_000 + seed), ccz_dual()
    best, starts = 0.0, 0
    while time.time() - started < limit:
        for _, a in search.configs[0]:
            for _, b in search.configs[1]:
                x_y = search.maximise(dual, a, b, rounds=40)
                best, starts = max(best, x_y[0]), starts + 1
    return {"dual_value": float((dual * gate_moments(math.pi, 2, 1)).sum()), "starts": starts, "maximum": best}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--time-limit", type=float, default=300.0)
    parser.add_argument("--dual-seconds", type=float, default=60.0)
    args = parser.parse_args()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        runs = pool.map(solve_case, [(*case, 11 + i + 100 * s, args.time_limit) for s in range(SEEDS) for i, case in enumerate(CASES)])
        checks = list(pool.map(check_dual, [(i, args.dual_seconds) for i in range(args.workers)]))
        runs = list(runs)
    cases = []
    for i in range(len(CASES)):
        same = runs[i :: len(CASES)]
        cases.append({**min(same, key=lambda r: r["found_gamma"]), "found_gamma_per_seed": [r["found_gamma"] for r in same]})
    for r in cases:
        print(f"{r['m']}+{r['n']} alpha={r['alpha_over_pi']}pi chain {r['chain_gamma'] ** 2:.4f} found {r['found_gamma'] ** 2:.4f} "
              f"max {r['last_round_max']:.7f} residual {r['moment_residual']:.1e} channel {r['channel_error']:.1e} gap {r['longest_gap']} "
              f"seeds {[round(g**2, 4) for g in r['found_gamma_per_seed']]} converged {r['converged']} ({r['runtime_s']:.0f}s)")
    print("longest gap over all runs:", max(r["longest_gap"] for r in runs))
    dual = {"dual_value": checks[0]["dual_value"], "starts": sum(c["starts"] for c in checks), "maximum": max(c["maximum"] for c in checks)}
    print("CCZ dual point:", dual)
    OUT_JSON.write_text(json.dumps({"cases": cases, "longest_gap": max(r["longest_gap"] for r in runs), "ccz_dual_check": dual}, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
