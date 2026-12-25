"""Proposition: on two fragments the chain cut is cheaper than every recursive Sleator-Weinfurter lowering."""

import itertools
import json
import math
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import numpy as np
import pytest
from qiskit import QuantumCircuit
from qiskit.quantum_info import Operator

from certicut.costs.chain_cut import chain_correction, chain_cut_gamma
from certicut.costs.multi_qubit import _append_gray_c3p, build_candidates_for_gate


@lru_cache(maxsize=None)
def cheapest_lowering(alpha: float, m: int, n: int) -> float:
    """Smallest product of 1-norms over all orderings, for m qubits in one fragment and n in the other."""
    if min(m, n) == 0:
        return 1.0
    if m + n == 2:
        return 1.0 + 2.0 * abs(math.sin(alpha / 2.0))
    best = math.inf
    for first, second in itertools.product((0, 1), repeat=2):  # fragments of sigma_0 and sigma_1
        if first == second and (m, n)[first] < 2:
            continue
        without_first = cheapest_lowering(alpha / 2.0, m - (first == 0), n - (first == 1))
        without_second = cheapest_lowering(alpha / 2.0, m - (second == 0), n - (second == 1))
        best = min(best, without_first**2 * without_second * (9.0 if first != second else 1.0))
    return best


def test_moment_identities_are_exact() -> None:
    """The angles are multiples of pi/2, so integer vectors and fractions suffice."""
    u = {0: (1, 1, 0), 1: (1, 0, 1), 2: (1, -1, 0), -1: (1, 0, -1)}

    def total(atoms):
        return [[sum(w * u[p][i] * u[q][j] for w, p, q in atoms) for j in range(3)] for i in range(3)]

    half, quarter = Fraction(1, 2), Fraction(1, 4)
    assert total([(half, 0, 0), (half, 2, 2)]) == [[1, 0, 0], [0, 1, 0], [0, 0, 0]]  # coefficient of 1
    assert total([(half, 0, 0), (-half, 2, 2)]) == [[0, 1, 0], [1, 0, 0], [0, 0, 0]]  # coefficient of chi
    entry = [(sign * quarter, a, sign) for a in (0, 2) for sign in (1, -1)]
    assert total(entry) == [[0, 0, 1], [0, 0, 0], [0, 0, 0]]
    assert total([(w, q, p) for w, p, q in entry]) == [[0, 0, 0], [0, 0, 0], [1, 0, 0]]
    assert sum(abs(w) for w, _, _ in entry) == 1


def test_constants_are_exact() -> None:
    def c(j: int) -> Fraction:
        return Fraction(2 * (2**j - 2), 3 * (2**j - 1))

    for k in range(2, 41):
        assert all(2 ** (k - 1) * (1 + c(m) + c(k + 1 - m)) <= 3 ** (k - 1) for m in range(1, k + 1))


@pytest.mark.parametrize("m,n", [(2, 1), (3, 1), (2, 2), (4, 1), (3, 2)])
def test_every_step_of_the_proof(m: int, n: int) -> None:
    k = m + n - 1
    factor = 1.0 + chain_correction(m) + chain_correction(n)
    assert 2 ** (k - 1) * factor <= 3 ** (k - 1)
    for alpha in np.linspace(0.02, math.pi, 20):
        chain = chain_cut_gamma(float(alpha), m, n)
        upper = 1.0 + 2.0 * math.sin(alpha / 2.0) * factor
        lower = min(9.0, (1.0 + 2.0 * math.sin(alpha / 2**k)) ** (3 ** (k - 1)))
        assert chain <= upper + 1e-9
        assert upper < lower
        assert lower <= cheapest_lowering(float(alpha), m, n) + 1e-9


def split_cost(candidates, side) -> float:
    return min(sum(w for (u, v), w in c.edge_log_weights if side[u] != side[v]) for c in candidates)


def test_library_ccp_candidates_match_the_recursion() -> None:
    for alpha in (0.05, 0.7, 2.0, math.pi):
        candidates = build_candidates_for_gate("ccp", (0, 1, 2), alpha, direct_cut_mode="none")
        assert split_cost(candidates, (0, 0, 1)) / 2.0 == pytest.approx(math.log(cheapest_lowering(alpha, 2, 1)), abs=1e-9)


def simplified_recursive_circuits() -> set:
    """Gate counts per wire pair of C^3P for every choice of orderings, after removing redundant gates.

    Two CP gates on wires that carry the same pair of parities are merged; then CX pairs that meet cancel.
    """

    def ccp(sign: int, a: int, b: int, c: int) -> list:
        return [("p", sign, b, c), ("x", a, b), ("p", -sign, b, c), ("x", a, b), ("p", sign, a, c)]

    def simplify(gates: list) -> list:
        parity, seen, out = [1, 2, 4, 8], {}, []
        for gate in gates:
            if gate[0] == "x":
                parity[gate[2]] ^= parity[gate[1]]
                out.append(gate)
                continue
            _, sign, u, v = gate
            key = frozenset((parity[u], parity[v]))
            if key in seen:
                _, old, u, v = out[seen[key]]
                out[seen[key]] = ("p", old + sign, u, v)
            else:
                seen[key] = len(out)
                out.append(gate)
        assert parity == [1, 2, 4, 8]
        out = [g for g in out if g[0] == "x" or g[1] != 0]
        i = 0
        while i < len(out):
            partner = None
            if out[i][0] == "x":
                _, control, target = out[i]
                for j in range(i + 1, len(out)):
                    if out[j] == out[i]:
                        partner = j
                        break
                    if out[j][0] == "p" and target in out[j][2:]:
                        break
                    if out[j][0] == "x" and (out[j][1] == target or out[j][2] == control):
                        break
            if partner is None:
                i += 1
            else:
                del out[partner], out[i]
                i = 0
        return out

    counts = set()
    for s0, s1 in itertools.permutations(range(4), 2):
        rest = [q for q in range(4) if q not in (s0, s1)]
        cx = [("x", s0, s1)]
        for o1, o2 in itertools.product(itertools.permutations([s1, *rest]), repeat=2):
            for o3 in itertools.permutations([s0, *rest]):
                gates = simplify(ccp(1, *o1) + cx + ccp(-1, *o2) + cx + ccp(1, *o3))
                keys = [("x" if g[0] == "x" else abs(g[1]), *sorted(g[-2:])) for g in gates]
                counts.add(tuple(sorted(((k, keys.count(k)) for k in set(keys)), key=str)))
    return counts


def test_library_c3p_candidates_reach_the_best_ordering() -> None:
    """The recursive 2+2 family and the Gray-code network cover the optimum over all orderings."""
    circuits = simplified_recursive_circuits()
    for alpha in np.linspace(0.05, math.pi, 25):
        candidates = build_candidates_for_gate("c3p", (0, 1, 2, 3), float(alpha), direct_cut_mode="none")
        cost = {"x": 2.0 * math.log(3.0), **{s: 2.0 * math.log(1.0 + 2.0 * math.sin(s * alpha / 8.0)) for s in range(1, 5)}}
        for side in ((0, 0, 1, 1), (0, 0, 0, 1), (0, 0, 1, 2)):
            best = min(sum(n * cost[kind] for (kind, u, v), n in c if side[u] != side[v]) for c in circuits)
            assert split_cost(candidates, side) == pytest.approx(best, abs=1e-9)
    third = build_candidates_for_gate("c3p", (0, 1, 2, 3), math.pi / 4.0, direct_cut_mode="none")
    assert math.exp(split_cost(third, (0, 0, 0, 1))) == pytest.approx(12.2578, abs=1e-3)


@pytest.mark.parametrize("k", range(2, 9))
def test_gray_code_network_is_dearer_than_the_chain_cut(k: int) -> None:
    """Only the target separated: 2^k - 1 crossing phases of angle alpha / 2^(k-1)."""
    c = Fraction(2 * (2**k - 2), 3 * (2**k - 1))
    assert 2 ** (k - 1) * (1 + c) <= 2**k - 1
    for alpha in np.linspace(0.02, math.pi, 20):
        network = (1.0 + 2.0 * math.sin(alpha / 2**k)) ** (2**k - 1)
        assert chain_cut_gamma(float(alpha), k, 1) < network


def test_every_other_split_of_the_gray_code_network_cuts_two_cx() -> None:
    qc = QuantumCircuit(4)
    _append_gray_c3p(qc, 0, 1, 2, 3, 0.7)
    phase = np.ones(16, dtype=complex)
    phase[15] = np.exp(0.7j)
    assert np.allclose(Operator(qc).data, np.diag(phase), atol=1e-12)
    pairs = [(i.operation.name, {qc.find_bit(q).index for q in i.qubits}) for i in qc.data]
    assert [name for name, _ in pairs].count("cp") == 7
    for mask in range(1, 15):
        side = {q for q in range(4) if mask >> q & 1}
        crossing = sum(name == "cx" and len(pair & side) == 1 for name, pair in pairs)
        assert crossing == 0 if side in ({3}, {0, 1, 2}) else crossing >= 2


@pytest.mark.parametrize("arity", [5, 6])
def test_qiskit_lowering_of_larger_gates_is_dearer(arity: int) -> None:
    """The proposition does not cover these gates, so every split is compared directly."""
    qubits = tuple(range(arity))
    lowering = build_candidates_for_gate("mcz", qubits, math.pi, direct_cut_mode="none")
    for held in range(1, arity // 2 + 1):
        chain = 2.0 * math.log(chain_cut_gamma(math.pi, arity - held, held))
        for side in itertools.combinations(qubits, held):
            cost = min(sum(w for (u, v), w in c.edge_log_weights if (u in side) != (v in side)) for c in lowering)
            assert cost > chain + math.log(200.0)


def test_cheaper_wire_cuts_never_give_a_dearer_plan() -> None:
    results = Path(__file__).resolve().parents[1] / "results" / "racf"
    local, locc = (
        {r["name"]: r for r in json.loads((results / f"racf_wire_mip{suffix}.json").read_text(encoding="utf-8"))["benchmarks"]}
        for suffix in ("", "_locc")
    )
    for name, row in locc.items():
        for variant in ("wire", "wire_anc", "lowered_wire"):
            plan = local[name][variant]
            assert row[variant]["log_cost"] <= plan["log_cost"] - plan.get("wire_cuts", 0) * math.log(16.0 / 9.0) + 1e-6
