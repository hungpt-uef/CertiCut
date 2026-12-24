"""Numerical search for cuts of CCZ that apply a fixed unitary between two rounds of measurements.

Proposition 4 covers operations with one round of adaptive measurements between two unitaries. Here an
operation is: unitary, adaptive computational-basis measurements, unitary, adaptive measurements, unitary.
The unitaries never depend on an outcome; outcomes only choose which qubit is measured next (or none) and
the sign of the shot. There is no ancilla, no reset and no conditioned gate.

As in run_chain_cut_optimality.py, averaging over U + 1 leaves 7 real numbers per side and the smallest
1-norm is a linear program, solved by column generation. The pricing problem is not convex, so the result
is an upper bound. ``verify`` uses only the stored unitaries, outcomes and coefficients: it rebuilds the
full channel, averaged over a finite 2-design, and compares it with CCZ.

Outputs: results/racf/ccz_multi_round_cut.json.  ``--verify`` only checks the stored cut.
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
from pathlib import Path
from typing import Any

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np  # noqa: E402
from scipy.optimize import linprog  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
for p in (ROOT, ROOT / "scripts"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from run_chain_cut_optimality import chain_columns, conjugations, gate_moments  # noqa: E402

OUT_JSON = ROOT / "results" / "racf" / "ccz_multi_round_cut.json"
QUBITS = (2, 1)

Outcome = tuple[tuple[tuple[int, ...], ...], int]  # basis states kept in each round, sign


def measurement_trees(k: int) -> list[tuple[tuple[int, ...], ...]]:
    """All adaptive computational-basis measurements of k qubits, as partitions of the basis states."""
    def split(states: tuple[int, ...], free: tuple[int, ...]) -> set[frozenset]:
        out = {frozenset([states])}
        for q in free:
            rest = tuple(r for r in free if r != q)
            low, high = (tuple(s for s in states if (s >> q) & 1 == v) for v in (0, 1))
            out |= {a | b for a in split(low, rest) for b in split(high, rest)}
        return out

    return sorted(tuple(sorted(t)) for t in split(tuple(range(2**k)), tuple(range(k))))


def coordinates(k: np.ndarray) -> np.ndarray:
    """The 7 invariants of every Kraus operator, shape (..., 7)."""
    t, q = np.trace(k[..., :-1, :-1], axis1=-2, axis2=-1), k[..., -1, -1]
    z = t * q.conj()
    return np.stack([(np.abs(k[..., :-1, :-1]) ** 2).sum((-1, -2)), (np.abs(k[..., :-1, -1]) ** 2).sum(-1),
                     (np.abs(k[..., -1, :-1]) ** 2).sum(-1), np.abs(q) ** 2, np.abs(t) ** 2, z.real, z.imag], -1)


def gradient(k: np.ndarray, f: np.ndarray) -> np.ndarray:
    f = f[:, None, :]
    out, t, q, c = np.empty_like(k), np.trace(k[..., :-1, :-1], axis1=-2, axis2=-1), k[..., -1, -1], (f[..., 5] - 1j * f[..., 6]) / 2
    out[..., :-1, :-1] = f[..., 0, None, None] * k[..., :-1, :-1]
    out[..., :-1, -1], out[..., -1, :-1] = f[..., 1, None] * k[..., :-1, -1], f[..., 2, None] * k[..., -1, :-1]
    i = np.arange(k.shape[-1] - 1)
    out[..., i, i] += (f[..., 4] * t + c.conj() * q)[..., None]
    out[..., -1, -1] = f[..., 3] * q + c * t
    return out


def polar(x: np.ndarray) -> np.ndarray:
    u, _, v = np.linalg.svd(x)
    return u @ v


def dagger(x: np.ndarray) -> np.ndarray:
    return x.conj().swapaxes(-1, -2)


class Side:
    """A batch of operations on one side: unitaries (B, rounds + 1, d, d), masks (B, O, rounds, d), signs (B, O)."""

    def __init__(self, unitaries: np.ndarray, masks: np.ndarray, signs: np.ndarray) -> None:
        self.u, self.masks, self.signs = unitaries, masks, signs

    def kraus(self) -> np.ndarray:
        k = np.broadcast_to(self.u[:, None, 0], self.signs.shape + self.u.shape[-2:])
        for r in range(self.masks.shape[2]):
            k = self.u[:, None, r + 1] @ (self.masks[:, :, r, :, None] * k)
        return k

    def vector(self) -> np.ndarray:
        return np.einsum("bo,boi->bi", self.signs, coordinates(self.kraus()))

    def ascend(self, f: np.ndarray, steps: int) -> None:
        """Raise f . vector by shifted polar steps, one unitary at a time."""
        d, rounds = self.u.shape[-1], self.masks.shape[2]
        shift = 0.7 * (np.abs(f[:, :4]).max(1) + np.abs(f[:, 4]) * (d - 1) + np.hypot(f[:, 5], f[:, 6]) * math.sqrt(d))
        for _ in range(steps):
            for target in range(rounds + 1):
                g = gradient(self.kraus(), f) * self.signs[..., None, None]
                right = np.broadcast_to(np.eye(d, dtype=complex), g.shape)
                for r in range(target):
                    right = self.masks[:, :, r, :, None] * (self.u[:, None, r] @ right)
                left = np.broadcast_to(np.eye(d, dtype=complex), g.shape)
                for r in range(rounds, target, -1):
                    left = (left @ self.u[:, None, r]) * self.masks[:, :, r - 1, None, :]
                total = (dagger(left) @ g @ dagger(right)).sum(1)
                self.u[:, target] = polar(total + shift[:, None, None] * self.u[:, target])


def random_unitary(rng: np.random.Generator, shape: tuple[int, ...], d: int) -> np.ndarray:
    return polar(rng.normal(size=(*shape, d, d)) + 1j * rng.normal(size=(*shape, d, d)))


def random_outcomes(rng: np.random.Generator, trees: list, rounds: int) -> list[Outcome]:
    """Each branch chooses its next measurement from its own outcomes; signs are random."""
    branches: list[tuple] = [()]
    for _ in range(rounds):
        branches = [b + (s,) for b in branches for s in trees[rng.integers(len(trees))]]
    return [(b, int(rng.choice((1, -1)))) for b in branches]


def pack(ops: list[tuple[np.ndarray, list[Outcome]]], d: int, rounds: int) -> Side:
    size = max(len(o) for _, o in ops)
    masks, signs = np.zeros((len(ops), size, rounds, d)), np.zeros((len(ops), size))
    for b, (_, out) in enumerate(ops):
        for o, (sets, sign) in enumerate(out):
            signs[b, o] = sign
            for r, s in enumerate(sets):
                masks[b, o, r, list(s)] = 1.0
    return Side(np.array([u for u, _ in ops]), masks, signs)


def price(job: tuple) -> list[tuple[float, np.ndarray, tuple]]:
    """Local maxima of |x^T dual y| over a batch of random or restarted operations."""
    dual, seed, batch, rounds, restarts, sweeps = job
    rng = np.random.default_rng(seed)
    ops: list[list] = [[], []]
    for i in range(batch):
        for s, k in enumerate(QUBITS):
            if i < len(restarts):
                ops[s].append((np.array(restarts[i][s][0]), restarts[i][s][1]))
            else:
                ops[s].append((random_unitary(rng, (rounds + 1,), 2**k), random_outcomes(rng, measurement_trees(k), rounds)))
    a, b = (pack(ops[s], 2 ** QUBITS[s], rounds) for s in (0, 1))
    sign = np.sign(np.einsum("bi,ij,bj->b", a.vector(), dual, b.vector()))[:, None]
    sign[sign == 0] = 1.0
    for _ in range(sweeps):
        a.ascend(sign * (b.vector() @ dual.T), 3)
        b.ascend(sign * (a.vector() @ dual), 3)
    x, y = a.vector(), b.vector()
    value = np.abs(np.einsum("bi,ij,bj->b", x, dual, y))
    return [(float(value[i]), np.outer(x[i], y[i]).ravel(), ((a.u[i], ops[0][i][1]), (b.u[i], ops[1][i][1])))
            for i in np.flatnonzero(value > 1 + 1e-7)]


def twirled(u: np.ndarray, outcomes: list[Outcome]) -> np.ndarray:
    """Superoperator (row-major vec) of an operation, averaged over U + 1."""
    d = u.shape[-1]
    v, total = conjugations(int(math.log2(d))), np.zeros((d * d, d * d), complex)
    for sets, sign in outcomes:
        k = u[0]
        for r, s in enumerate(sets):
            k = u[r + 1] @ (np.isin(np.arange(d), s)[:, None] * k)
        kraus = (dagger(v) @ k @ v).reshape(len(v), -1)
        total += sign * kraus.T @ kraus.conj() / len(v)
    return total.reshape(d, d, d, d).transpose(0, 2, 1, 3).reshape(d * d, d * d)


def verify(path: Path = OUT_JSON) -> dict[str, float]:
    """Check the stored cut from its unitaries, outcomes and coefficients alone."""
    data = json.loads(path.read_text(encoding="utf-8"))
    trees = {k: measurement_trees(k) for k in QUBITS}
    channel, norm, unitary_error = np.zeros((64, 64), complex), 0.0, 0.0
    for term in data["terms"]:
        sides = []
        for name, k in zip("AB", QUBITS):
            u = np.array(term[name]["re"]) + 1j * np.array(term[name]["im"])
            unitary_error = max(unitary_error, float(np.abs(u @ dagger(u) - np.eye(2**k)).max()))
            out = [(tuple(tuple(s) for s in o["kept"]), o["sign"]) for o in term[name]["outcomes"]]
            assert all(sign in (1, -1) for _, sign in out)
            # every round is an adaptive measurement whose choice depends on the earlier outcomes only
            prefixes: set[tuple] = {()}
            for r in range(data["rounds"]):
                following = {p: sorted({sets[r] for sets, _ in out if sets[:r] == p}) for p in prefixes}
                assert all(tuple(f) in trees[k] for f in following.values())
                prefixes = {p + (s,) for p, f in following.items() for s in f}
            assert len(prefixes) == len(out)
            sides.append(twirled(u, out))
        channel += term["coefficient"] * np.kron(*sides)
        norm += abs(term["coefficient"])
    # vec order of kron: (a a' b b'); the gate is diagonal in it
    states = list(itertools.product(range(4), range(4), range(2), range(2)))
    ccz = lambda a, b: -1.0 if (a, b) == (3, 1) else 1.0  # noqa: E731
    exact = np.diag([ccz(a, b) * ccz(a2, b2) for a, a2, b, b2 in states])
    return {"terms": len(data["terms"]), "one_norm": norm, "overhead": norm**2,
            "channel_error": float(np.abs(channel - exact).max()), "unitary_error": unitary_error}


def solve(matrix: np.ndarray, target: np.ndarray):
    res = linprog(np.ones(2 * matrix.shape[1]), A_eq=np.hstack([matrix, -matrix]), b_eq=target, bounds=(0, None), method="highs")
    if res.status:
        raise RuntimeError(res.message)
    n = matrix.shape[1]
    return res.x[:n] - res.x[n:], res.eqlin.marginals.reshape(7, 7), res.fun


def search(args: argparse.Namespace, seed: int) -> dict[str, Any]:
    started, rng = time.time(), np.random.default_rng(seed)
    target = gate_moments(math.pi, 2, 1).ravel()
    chain = chain_columns(math.pi, 2, 1)[1]
    columns, ops = list(chain), [None] * len(chain)
    batch_id = silent = 0
    with ProcessPoolExecutor(args.workers) as pool:
        while True:
            if chain and len(columns) > 1500:  # from here on every column is an explicit operation
                columns, ops, chain = columns[len(chain):], ops[len(chain):], []
            w, dual, value = solve(np.array(columns).T, target)
            if silent >= args.silent_batches * args.workers or time.time() - started > args.time_limit:
                break
            active = [i for i in range(len(chain), len(columns)) if abs(w[i]) > 1e-9]
            jobs = []
            for _ in range(args.workers):
                picks = [ops[i] for i in rng.permutation(active)[: args.batch // 3]]
                batch_id += 1
                jobs.append((dual, [seed, batch_id], args.batch, args.rounds, picks, 24))
            found = [c for r in pool.map(price, jobs) for c in r]
            if found:
                silent = 0
            else:
                silent += args.workers
            for _, column, op in found:
                columns.append(column)
                ops.append(op)
            print(f"{time.time() - started:5.0f}s  Gamma {value**2:.5f}  columns {len(columns)}  violated {len(found)}"
                  f"  max {max([f[0] for f in found], default=1.0):.6f}", flush=True)
            if len(columns) > 4000:  # keep the active columns and the most recent ones
                keep = [i for i in range(len(columns)) if i < len(chain) or abs(w[i] if i < len(w) else 1) > 1e-9 or i >= len(columns) - 2500]
                columns, ops = [columns[i] for i in keep], [ops[i] for i in keep]
    assert not chain
    matrix = np.array(columns).T
    used = np.flatnonzero(np.abs(w) > 1e-9)
    w = np.linalg.lstsq(matrix[:, used], target, rcond=None)[0]
    terms: list[dict[str, Any]] = []
    for c, j in zip(w, used):
        term: dict[str, Any] = {"coefficient": float(c)}
        for name, (u, out) in zip("AB", ops[j]):
            term[name] = {"re": u.real.tolist(), "im": u.imag.tolist(), "outcomes": [{"kept": s, "sign": g} for s, g in out]}
        terms.append(term)
    return {"gate": "CCZ", "split": "2+1", "rounds": args.rounds, "seed": seed, "one_norm": float(np.abs(w).sum()),
            "overhead": float(np.abs(w).sum() ** 2), "runtime_s": time.time() - started, "batches_without_violation": silent,
            "converged": silent >= args.silent_batches * args.workers, "batch": args.batch, "terms": terms}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--rounds", type=int, default=2)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--time-limit", type=float, default=420.0)
    parser.add_argument("--silent-batches", type=int, default=10, help="stop after this many batches per worker find nothing")
    parser.add_argument("--batch", type=int, default=96)
    parser.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3, 4, 5], help="independent runs; the cheapest cut is stored")
    parser.add_argument("--out", type=Path, default=OUT_JSON)
    args = parser.parse_args()
    if args.verify:
        print(verify(args.out))
        return
    runs = []
    for seed in args.seeds:
        runs.append(search(args, seed))
        print(f"seed {seed}: Gamma {runs[-1]['overhead']:.5f}, {len(runs[-1]['terms'])} terms, converged {runs[-1]['converged']}", flush=True)
    best = min(runs, key=lambda r: r["overhead"])
    best = {**best, "overhead_per_seed": {str(r["seed"]): r["overhead"] for r in runs}}
    args.out.write_text(json.dumps(best), encoding="utf-8")
    print(verify(args.out))


if __name__ == "__main__":
    main()
