"""Representation-Aware Cut Finding (RACF): joint multi-qubit decomposition & K-way partitioning MIP.

Jointly optimizes:
1. A capacitated K-way qubit partition ``P = (F_1, ..., F_K)`` with Kaibel-Pfetsch
   partitioning-orbitope symmetry breaking (reusing the exact policy of ``k_partition.py``).
2. For each multi-qubit gate ``g`` (either native pre-lowering or certified-lifted 3-qubit
   Sleator-Weinfurter / Toffoli block), one candidate decomposition ``d in D_g``:
   - a 2-qubit lowering orientation (6 full-S_3 SW orientations for 3q, S_4-symmetric
     recursive SW and Gray-code families for 4q, or consolidated Qiskit lowering for arity >= 5), or
   - a direct ZX-calculus multi-controlled cut prior to lowering (Schumann et al. 2025
     with gamma = 3 per bridge cut / 1 clean ancilla, or Ufrecht et al. 2023 ancilla-free), or
   - for CCP/C^3P with another angle, in the one-ancilla mode, an AND-ancilla rewrite that cuts
     a single CP(alpha) (at most one clean ancilla per fragment, gate spanning two fragments), or
   - in both direct modes, the ancilla-free chain cut of a multi-controlled phase spanning two
     fragments, whose cost depends on how many of the gate's qubits each side holds.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from itertools import product
from math import exp, isfinite, log
import sys
from time import perf_counter
from typing import Any, Sequence

from pyscipopt import Model, quicksum
from qiskit import QuantumCircuit
from qiskit.transpiler import PassManager
from qiskit.transpiler.passes import Collect2qBlocks, ConsolidateBlocks

from certicut.costs.multi_qubit import (
    CandidateDecomposition,
    DirectCutMode,
    MultiQubitGateSpec,
    RACFCircuitStructure,
    append_candidate_to_circuit,
    extract_racf_structure,
    two_qubit_qpd_log_cost,
)
from certicut.optimization.certificate import Certificate, make_certificate
from certicut.optimization.k_partition import _capacities
from certicut.optimization.scip_core import SCIP_TOLERANCE_LABEL


@dataclass(frozen=True)
class RACFSelection:
    """Chosen decomposition candidate for one multi-qubit decision gate."""

    gate_index: int
    gate_kind: str
    qubits: tuple[int, ...]
    candidate_index: int
    candidate_id: str
    candidate_kind: str
    strategy: str
    lifted: bool
    spanned_fragments: int
    ancillas_used: int
    gate_log_cost: float


@dataclass(frozen=True)
class RACFResult:
    """Exact RACF MIP solution, chosen decompositions, and realized circuit."""

    status: str
    num_fragments: int
    lower_capacities: tuple[int, ...]
    upper_capacities: tuple[int, ...]
    direct_cut_mode: DirectCutMode
    partition: tuple[int, ...] | None
    fragments: tuple[tuple[int, ...], ...]
    selections: tuple[RACFSelection, ...]
    cut_edges: tuple[tuple[int, int], ...]
    objective_log_cost: float | None
    gamma: float | None
    background_log_cost: float | None
    multi_qubit_2q_log_cost: float | None
    multi_qubit_direct_log_cost: float | None
    post_consolidation_log_cost: float | None
    num_multi_qubit_gates: int
    num_lifted_gates: int
    num_direct_cuts: int
    max_ancillas_per_cut: int
    certificate: Certificate | None
    nodes: int
    lp_iterations: int
    runtime_s: float
    bound_status: str
    tolerance: float
    realized_circuit: QuantumCircuit | None = None

    def summary_dict(self) -> dict[str, Any]:
        """JSON-serializable summary omitting the QuantumCircuit object."""
        data = asdict(self)
        data.pop("realized_circuit", None)
        return data


def _and_host_fragments(qubits: Sequence[int], partition: Sequence[int]) -> set[int]:
    """Fragments that hold two or more qubits of the gate, hence need an AND ancilla."""
    labels = [partition[q] for q in qubits]
    return {k for k in set(labels) if labels.count(k) >= 2}


def _gate_counts(qubits: Sequence[int], partition: Sequence[int]) -> list[int]:
    """Number of the gate's qubits in each fragment it touches."""
    labels = [partition[q] for q in qubits]
    return [labels.count(k) for k in sorted(set(labels))]


def _safe_gamma(objective_log_cost: float) -> float | None:
    return None if objective_log_cost > log(sys.float_info.max) else exp(objective_log_cost)


def _finite_bound(value: float) -> float | None:
    value = float(value)
    return value if isfinite(value) and abs(value) < 1e100 else None


def build_realized_circuit(
    structure: RACFCircuitStructure,
    selected_candidate_indices: Sequence[int],
) -> QuantumCircuit:
    """Materialize the unitary-equivalent circuit realizing RACF's chosen decompositions."""
    if len(selected_candidate_indices) != len(structure.multi_qubit_gates):
        raise ValueError("selected_candidate_indices length must match multi_qubit_gates")
    qc = QuantumCircuit(structure.num_qubits)
    for kind, idx in structure.timeline:
        if kind == "inst":
            inst = structure.work_circuit.data[idx]
            wires = [structure.work_circuit.find_bit(qb).index for qb in inst.qubits]
            qc.append(inst.operation, wires)
        elif kind == "mq":
            spec = structure.multi_qubit_gates[idx]
            cand = spec.candidates[selected_candidate_indices[idx]]
            if cand.strategy == "as_lowered":
                # Re-emit the original lowered window verbatim (exact by construction)
                for src_idx in spec.source_instruction_indices:
                    inst = structure.work_circuit.data[src_idx]
                    wires = [structure.work_circuit.find_bit(qb).index for qb in inst.qubits]
                    qc.append(inst.operation, wires)
            else:
                append_candidate_to_circuit(qc, spec, cand)
        else:
            raise ValueError(f"Unknown timeline entry kind '{kind}'")
    return qc


def evaluate_racf_solution(
    structure: RACFCircuitStructure,
    partition: Sequence[int],
    selected_candidate_indices: Sequence[int],
) -> tuple[float, float, float, float, tuple[RACFSelection, ...], tuple[tuple[int, int], ...]]:
    """Independently compute exact RACF log-overhead breakdown for a (partition, candidates) pair."""
    bg_cost = sum(
        weight
        for (u, v), weight in structure.background_edge_weights.items()
        if partition[u] != partition[v]
    )
    mq_2q_cost = 0.0
    mq_direct_cost = 0.0
    selections: list[RACFSelection] = []
    active_edges: set[tuple[int, int]] = set(structure.background_edge_weights.keys())

    for spec, cand_idx in zip(structure.multi_qubit_gates, selected_candidate_indices, strict=True):
        cand: CandidateDecomposition = spec.candidates[cand_idx]
        spanned = len({partition[q] for q in spec.qubits})
        if cand.kind == "2q_lowering":
            gate_cost = 0.0
            for (u, v), weight in cand.edge_log_weights:
                active_edges.add((u, v))
                if partition[u] != partition[v]:
                    gate_cost += weight
            mq_2q_cost += gate_cost
            ancillas = 0
        else:
            cost = cand.direct_log_cost(_gate_counts(spec.qubits, partition))
            if cost is None:
                raise ValueError(f"the {cand.kind} candidate only spans two fragments")
            gate_cost = cost
            mq_direct_cost += gate_cost
            ancillas = cand.ancillas_required if spanned > 1 else 0
            if cand.kind == "and_ancilla":
                ancillas = len(_and_host_fragments(spec.qubits, partition)) if spanned > 1 else 0

        selections.append(
            RACFSelection(
                gate_index=spec.gate_index,
                gate_kind=spec.gate_kind,
                qubits=spec.qubits,
                candidate_index=cand_idx,
                candidate_id=cand.candidate_id,
                candidate_kind=cand.kind,
                strategy=cand.strategy,
                lifted=spec.lifted,
                spanned_fragments=spanned,
                ancillas_used=ancillas,
                gate_log_cost=gate_cost,
            )
        )

    total = bg_cost + mq_2q_cost + mq_direct_cost
    cut_edges = tuple(sorted(e for e in active_edges if partition[e[0]] != partition[e[1]]))
    return total, bg_cost, mq_2q_cost, mq_direct_cost, tuple(selections), cut_edges


def _post_consolidation_cost(realized: QuantumCircuit, partition: Sequence[int]) -> float | None:
    """Score realized circuit after 2q consolidation when all gates have arity <= 2."""
    if any(len(inst.qubits) > 2 for inst in realized.data):
        return None
    consolidated = PassManager([Collect2qBlocks(), ConsolidateBlocks(force_consolidate=True)]).run(realized)
    total = 0.0
    for inst in consolidated.data:
        if len(inst.qubits) == 2:
            q0 = consolidated.find_bit(inst.qubits[0]).index
            q1 = consolidated.find_bit(inst.qubits[1]).index
            if partition[q0] != partition[q1]:
                total += two_qubit_qpd_log_cost(inst.operation)
    return total


def solve_racf_from_structure(
    structure: RACFCircuitStructure,
    *,
    num_fragments: int = 2,
    lower_capacities: Sequence[int] | None = None,
    upper_capacities: Sequence[int] | None = None,
    direct_cut_mode: DirectCutMode = "schumann",
    lp_strengthening: bool = True,
    symmetry_breaking: bool = True,
    time_limit_s: float | None = None,
    feasibility_tolerance: float | None = None,
    build_realized: bool = True,
    count_ancillas_in_capacity: bool = False,
    objective_limit: float | None = None,
    random_seed: int = 0,
) -> RACFResult:
    """Solve the exact joint RACF MIP on a pre-extracted ``RACFCircuitStructure``.

    With ``count_ancillas_in_capacity=True``, a direct cut that needs ``A`` ancillas must place
    them in one of the fragments the gate spans, and that fragment must have ``A`` free slots:
    ``load_k + A <= upper_k``.  Ancillas are assumed to be reset and reused between gates, so the
    constraint is per gate rather than cumulative.  This makes ancilla-assisted plans comparable
    with ancilla-free baselines at the same maximum fragment width.  The AND-ancilla candidate
    needs one free slot in every fragment that holds two or more qubits of the gate.

    ``objective_limit`` discards plans whose log-cost exceeds it; status "infeasible" then means that
    no plan reaches the limit.  ``random_seed`` only affects which of several tied optimal plans is returned.
    """
    n = structure.num_qubits
    lower, upper = _capacities(n, num_fragments, lower_capacities, upper_capacities)
    if time_limit_s is not None and time_limit_s < 0:
        raise ValueError("time_limit_s must be nonnegative")
    if feasibility_tolerance is not None and feasibility_tolerance <= 0:
        raise ValueError("feasibility_tolerance must be positive")
    if not structure.wire_links and (sum(lower) > n or sum(upper) < n):
        return RACFResult(
            status="infeasible",
            num_fragments=num_fragments,
            lower_capacities=lower,
            upper_capacities=upper,
            direct_cut_mode=direct_cut_mode,
            partition=None,
            fragments=(),
            selections=(),
            cut_edges=(),
            objective_log_cost=None,
            gamma=None,
            background_log_cost=None,
            multi_qubit_2q_log_cost=None,
            multi_qubit_direct_log_cost=None,
            post_consolidation_log_cost=None,
            num_multi_qubit_gates=len(structure.multi_qubit_gates),
            num_lifted_gates=sum(1 for g in structure.multi_qubit_gates if g.lifted),
            num_direct_cuts=0,
            max_ancillas_per_cut=0,
            certificate=None,
            nodes=0,
            lp_iterations=0,
            runtime_s=0.0,
            bound_status="capacity infeasible",
            tolerance=0.0,
            realized_circuit=None,
        )

    # Active edge universe: background edges union all candidate 2q edges
    edge_set: set[tuple[int, int]] = set(structure.background_edge_weights.keys())
    for spec in structure.multi_qubit_gates:
        for cand in spec.candidates:
            for e, _ in cand.edge_log_weights:
                edge_set.add(e)
    edges = tuple(sorted(edge_set))
    edge_to_idx = {e: idx for idx, e in enumerate(edges)}

    model = Model("certicut_racf")
    started = perf_counter()
    model.hideOutput(True)
    model.setIntParam("randomization/randomseedshift", random_seed)
    model.setIntParam("randomization/permutationseed", random_seed)
    if feasibility_tolerance is not None:
        model.setRealParam("numerics/feastol", feasibility_tolerance)
    if time_limit_s is not None:
        model.setRealParam("limits/time", time_limit_s)
    if objective_limit is not None:
        model.setObjlimit(objective_limit)

    # 1. Partition assignment variables a[i, k]
    a = {
        (q, k): model.addVar(vtype="B", name=f"a_{q}_{k}")
        for q in range(n)
        for k in range(num_fragments)
    }
    for q in range(n):
        model.addCons(quicksum(a[q, k] for k in range(num_fragments)) == 1)

    # Kaibel-Pfetsch partitioning-orbitope symmetry breaking for uniform capacities
    uniform_caps = len(set(lower)) == 1 and len(set(upper)) == 1
    if symmetry_breaking and uniform_caps:
        model.addCons(a[0, 0] == 1)
        for k in range(1, num_fragments):
            model.addCons(a[0, k] == 0)
            for i in range(1, n):
                model.addCons(a[i, k] <= quicksum(a[j, k - 1] for j in range(i)))

    # 2. Edge cut indicators z[e_idx] and locality variables y[e_idx, k]
    z = {e_idx: model.addVar(vtype="B", name=f"z_{e_idx}") for e_idx in range(len(edges))}
    y = {
        (e_idx, k): model.addVar(vtype="B", name=f"y_{e_idx}_{k}")
        for e_idx in range(len(edges))
        for k in range(num_fragments)
    }
    for e_idx, (u_q, v_q) in enumerate(edges):
        for k in range(num_fragments):
            model.addCons(y[e_idx, k] <= a[u_q, k])
            model.addCons(y[e_idx, k] <= a[v_q, k])
            model.addCons(y[e_idx, k] >= a[u_q, k] + a[v_q, k] - 1)
        model.addCons(z[e_idx] + quicksum(y[e_idx, k] for k in range(num_fragments)) == 1)

    links = [edge_to_idx[e] for e in structure.wire_links]

    def load(k: int) -> Any:
        """Device qubits used by fragment k; two uncut segments of one wire share a qubit."""
        return quicksum(a[q, k] for q in range(n)) - quicksum(y[e_idx, k] for e_idx in links)

    for k in range(num_fragments):
        model.addCons(load(k) >= lower[k])
        model.addCons(load(k) <= upper[k])

    # 3. Multi-qubit candidate selection x[g, d] and linearized cut costs
    x_cand: dict[tuple[int, int], Any] = {}
    obj_terms: list[Any] = [
        weight * z[edge_to_idx[e]]
        for e, weight in structure.background_edge_weights.items()
        if weight > 0.0
    ]

    for spec in structure.multi_qubit_gates:
        g_idx = spec.gate_index
        if not spec.candidates:
            raise ValueError(f"Multi-qubit gate {g_idx} ({spec.gate_kind}) has no candidates")
        for d_idx in range(len(spec.candidates)):
            x_cand[g_idx, d_idx] = model.addVar(vtype="B", name=f"x_{g_idx}_{d_idx}")
        model.addCons(quicksum(x_cand[g_idx, d_idx] for d_idx in range(len(spec.candidates))) == 1)

        direct_d_indices = [
            d_idx for d_idx, c in enumerate(spec.candidates) if c.kind != "2q_lowering"
        ]
        two_q_d_indices = [
            d_idx for d_idx, c in enumerate(spec.candidates) if c.kind == "2q_lowering"
        ]

        # 2q-lowering linearization u[g, d, e] >= x[g, d] + z[e] - 1
        u_vars_by_edge: dict[int, list[tuple[float, Any]]] = {}
        edge_weights_across_2q: dict[int, list[float]] = {}
        for d_idx in two_q_d_indices:
            cand = spec.candidates[d_idx]
            w_map = cand.weight_map()
            for e, w_val in w_map.items():
                if w_val <= 0.0:
                    continue
                e_idx = edge_to_idx[e]
                u_var = model.addVar(vtype="C", lb=0.0, ub=1.0, name=f"u_{g_idx}_{d_idx}_{e_idx}")
                model.addCons(u_var >= x_cand[g_idx, d_idx] + z[e_idx] - 1)
                obj_terms.append(w_val * u_var)
                u_vars_by_edge.setdefault(e_idx, []).append((w_val, u_var))
                edge_weights_across_2q.setdefault(e_idx, []).append(w_val)

        # Valid LP-strengthening inequality per gate-edge when all 2q candidates put positive weight on e
        if lp_strengthening and two_q_d_indices:
            direct_sum = quicksum(x_cand[g_idx, d_idx] for d_idx in direct_d_indices)
            for e_idx, w_list in edge_weights_across_2q.items():
                if len(w_list) == len(two_q_d_indices):
                    w_min = min(w_list)
                    if w_min > 0.0:
                        lhs = quicksum(w_val * u_var for w_val, u_var in u_vars_by_edge[e_idx])
                        model.addCons(lhs >= w_min * (z[e_idx] - direct_sum))

        # Direct ZX multi-qubit cut linearization via spanned-fragment count s_g = sum_k r_{g,k} - 1
        if direct_d_indices:
            r_vars = [
                model.addVar(vtype="C", lb=0.0, ub=1.0, name=f"r_{g_idx}_{k}")
                for k in range(num_fragments)
            ]
            for k in range(num_fragments):
                for q in spec.qubits:
                    model.addCons(r_vars[k] >= a[q, k])
                model.addCons(r_vars[k] <= quicksum(a[q, k] for q in spec.qubits))
            s_expr = quicksum(r_vars) - 1
            max_bridges = min(num_fragments, len(spec.qubits)) - 1
            for d_idx in direct_d_indices:
                cand = spec.candidates[d_idx]
                if cand.kind == "direct_chain":
                    # w[k, j] = 1 iff fragment k holds exactly j of the gate's qubits
                    arity = len(spec.qubits)
                    w = {
                        (k, j): model.addVar(vtype="B", name=f"w_{g_idx}_{k}_{j}")
                        for k in range(num_fragments)
                        for j in range(arity + 1)
                    }
                    for k in range(num_fragments):
                        model.addCons(quicksum(w[k, j] for j in range(arity + 1)) == 1)
                        model.addCons(
                            quicksum(j * w[k, j] for j in range(1, arity + 1))
                            == quicksum(a[q, k] for q in spec.qubits)
                        )
                    if max_bridges > 1:  # the chain cut joins two fragments only
                        model.addCons(s_expr <= 1 + (max_bridges - 1) * (1 - x_cand[g_idx, d_idx]))
                    # With two fragments, sizes j and arity - j cost the same, so each side pays half.
                    split_cost = quicksum(
                        0.5 * cand.split_log_costs[j - 1] * w[k, j]
                        for k in range(num_fragments)
                        for j in range(1, arity)
                    )
                    big_m = num_fragments * max(cand.split_log_costs)
                    v_var = model.addVar(vtype="C", lb=0.0, name=f"v_{g_idx}_{d_idx}")
                    model.addCons(v_var >= split_cost - big_m * (1 - x_cand[g_idx, d_idx]))
                    obj_terms.append(v_var)
                    continue
                v_var = model.addVar(vtype="C", lb=0.0, ub=float(max_bridges), name=f"v_{g_idx}_{d_idx}")
                model.addCons(v_var >= s_expr - max_bridges * (1 - x_cand[g_idx, d_idx]))
                obj_terms.append(cand.direct_bridge_log_cost * v_var)
                anc = int(cand.ancillas_required)
                if cand.kind == "and_ancilla":
                    if max_bridges > 1:  # one cut CP can only join two fragments
                        model.addCons(s_expr <= 1 + (max_bridges - 1) * (1 - x_cand[g_idx, d_idx]))
                    if count_ancillas_in_capacity:
                        for k in range(num_fragments):
                            h = model.addVar(vtype="B", name=f"hand_{g_idx}_{d_idx}_{k}")
                            for pos, q in enumerate(spec.qubits):
                                for q2 in spec.qubits[pos + 1 :]:
                                    # h = 1 if selected, cut, and fragment k holds both q and q2
                                    model.addCons(h >= x_cand[g_idx, d_idx] + s_expr + a[q, k] + a[q2, k] - 3)
                            model.addCons(load(k) + anc * h <= upper[k])
                elif count_ancillas_in_capacity and anc > 0 and max_bridges > 0:
                    # c = 1 iff candidate d is selected AND the gate spans >= 2 fragments
                    c_var = model.addVar(vtype="B", name=f"c_{g_idx}_{d_idx}")
                    model.addCons(c_var >= x_cand[g_idx, d_idx] + s_expr * (1.0 / max_bridges) - 1)
                    h_vars = [
                        model.addVar(vtype="B", name=f"h_{g_idx}_{d_idx}_{k}")
                        for k in range(num_fragments)
                    ]
                    model.addCons(quicksum(h_vars) >= c_var)
                    for k in range(num_fragments):
                        model.addCons(h_vars[k] <= r_vars[k])
                        model.addCons(load(k) + anc * h_vars[k] <= upper[k])

    model.setObjective(quicksum(obj_terms), "minimize")
    model.optimize()

    status = str(model.getStatus())
    tolerance = float(model.getParam("numerics/feastol"))
    primal = _finite_bound(model.getPrimalbound())
    if objective_limit is not None and primal is not None:
        # The primal bound starts at the limit, and SCIP may keep solutions that violate the limit.
        if model.getNSols() == 0 or model.getSolObjVal(model.getBestSol()) > objective_limit + tolerance:
            primal = None
    dual = _finite_bound(model.getDualbound())
    solution = model.getBestSol() if primal is not None else None
    runtime_s = perf_counter() - started
    nodes = int(model.getNNodes())
    lp_iters = int(model.getNLPIterations())

    if solution is None:
        return RACFResult(
            status=status,
            num_fragments=num_fragments,
            lower_capacities=lower,
            upper_capacities=upper,
            direct_cut_mode=direct_cut_mode,
            partition=None,
            fragments=(),
            selections=(),
            cut_edges=(),
            objective_log_cost=None,
            gamma=None,
            background_log_cost=None,
            multi_qubit_2q_log_cost=None,
            multi_qubit_direct_log_cost=None,
            post_consolidation_log_cost=None,
            num_multi_qubit_gates=len(structure.multi_qubit_gates),
            num_lifted_gates=sum(1 for g in structure.multi_qubit_gates if g.lifted),
            num_direct_cuts=0,
            max_ancillas_per_cut=0,
            certificate=None,
            nodes=nodes,
            lp_iterations=lp_iters,
            runtime_s=runtime_s,
            bound_status="no finite SCIP bound pair",
            tolerance=tolerance,
            realized_circuit=None,
        )

    partition = tuple(
        next(k for k in range(num_fragments) if model.getSolVal(solution, a[q, k]) > 0.5)
        for q in range(n)
    )
    selected_indices = tuple(
        next(
            d_idx
            for d_idx in range(len(spec.candidates))
            if model.getSolVal(solution, x_cand[spec.gate_index, d_idx]) > 0.5
        )
        for spec in structure.multi_qubit_gates
    )
    total, bg_cost, mq_2q_cost, mq_direct_cost, selections, cut_edges = evaluate_racf_solution(
        structure, partition, selected_indices
    )
    certificate = (
        make_certificate(dual, primal, tolerance=tolerance, certificate_kind="solver_tolerance")
        if primal is not None and dual is not None and dual <= primal + tolerance
        else None
    )
    fragments = tuple(
        tuple(q for q, label in enumerate(partition) if label == k)
        for k in range(num_fragments)
    )
    realized = build_realized_circuit(structure, selected_indices) if build_realized else None
    post_cons = _post_consolidation_cost(realized, partition) if realized is not None else None
    num_direct_cuts = sum(
        1 for sel in selections if sel.candidate_kind != "2q_lowering" and sel.spanned_fragments > 1
    )
    max_ancillas = max((sel.ancillas_used for sel in selections), default=0)

    return RACFResult(
        status=status,
        num_fragments=num_fragments,
        lower_capacities=lower,
        upper_capacities=upper,
        direct_cut_mode=direct_cut_mode,
        partition=partition,
        fragments=fragments,
        selections=selections,
        cut_edges=cut_edges,
        objective_log_cost=total,
        gamma=_safe_gamma(total),
        background_log_cost=bg_cost,
        multi_qubit_2q_log_cost=mq_2q_cost,
        multi_qubit_direct_log_cost=mq_direct_cost,
        post_consolidation_log_cost=post_cons,
        num_multi_qubit_gates=len(structure.multi_qubit_gates),
        num_lifted_gates=sum(1 for g in structure.multi_qubit_gates if g.lifted),
        num_direct_cuts=num_direct_cuts,
        max_ancillas_per_cut=max_ancillas,
        certificate=certificate,
        nodes=nodes,
        lp_iterations=lp_iters,
        runtime_s=runtime_s,
        bound_status=SCIP_TOLERANCE_LABEL if certificate is not None else "no finite SCIP bound pair",
        tolerance=tolerance,
        realized_circuit=realized,
    )


def solve_racf(
    circuit: QuantumCircuit,
    *,
    num_fragments: int = 2,
    lower_capacities: Sequence[int] | None = None,
    upper_capacities: Sequence[int] | None = None,
    direct_cut_mode: DirectCutMode = "schumann",
    lift_lowered_3q: bool = True,
    consolidate_background_2q: bool = True,
    lp_strengthening: bool = True,
    symmetry_breaking: bool = True,
    time_limit_s: float | None = None,
    feasibility_tolerance: float | None = None,
    build_realized: bool = True,
    count_ancillas_in_capacity: bool = False,
    random_seed: int = 0,
) -> RACFResult:
    """Extract multi-qubit structure and solve the exact joint RACF MIP."""
    structure = extract_racf_structure(
        circuit,
        direct_cut_mode=direct_cut_mode,
        lift_lowered_3q=lift_lowered_3q,
        consolidate_background_2q=consolidate_background_2q,
    )
    return solve_racf_from_structure(
        structure,
        num_fragments=num_fragments,
        lower_capacities=lower_capacities,
        upper_capacities=upper_capacities,
        direct_cut_mode=direct_cut_mode,
        lp_strengthening=lp_strengthening,
        symmetry_breaking=symmetry_breaking,
        time_limit_s=time_limit_s,
        feasibility_tolerance=feasibility_tolerance,
        build_realized=build_realized,
        count_ancillas_in_capacity=count_ancillas_in_capacity,
        random_seed=random_seed,
    )


def _iter_feasible_partitions(
    num_qubits: int,
    num_fragments: int,
    lower: tuple[int, ...],
    upper: tuple[int, ...],
) -> list[tuple[int, ...]]:
    """Enumerate all feasible capacitated K-way partitions (for small-n verification)."""
    results: list[tuple[int, ...]] = []
    counts = [0] * num_fragments
    current = [0] * num_qubits
    uniform_caps = len(set(lower)) == 1 and len(set(upper)) == 1

    def dfs(q: int, max_used: int) -> None:
        if q == num_qubits:
            if all(lower[k] <= counts[k] <= upper[k] for k in range(num_fragments)):
                results.append(tuple(current))
            return
        remaining = num_qubits - q
        # Prune if remaining qubits cannot fill lower bounds
        deficit = sum(max(0, lower[k] - counts[k]) for k in range(num_fragments))
        if deficit > remaining:
            return
        limit_k = min(num_fragments, max_used + 2) if uniform_caps else num_fragments
        for k in range(limit_k):
            if counts[k] < upper[k]:
                current[q] = k
                counts[k] += 1
                dfs(q + 1, max(max_used, k))
                counts[k] -= 1

    dfs(0, -1)
    return results


def brute_force_racf(
    circuit: QuantumCircuit,
    *,
    num_fragments: int = 2,
    lower_capacities: Sequence[int] | None = None,
    upper_capacities: Sequence[int] | None = None,
    direct_cut_mode: DirectCutMode = "schumann",
    lift_lowered_3q: bool = True,
    consolidate_background_2q: bool = True,
    count_ancillas_in_capacity: bool = False,
) -> tuple[float, tuple[int, ...], tuple[int, ...]]:
    """Exact exhaustive RACF oracle for small circuits (independent MIP cross-check).

    Exploits separability across multi-qubit gates for any fixed partition ``P``:
    for each feasible ``P``, picks the minimum-cost candidate independently per gate ``g``.
    """
    structure = extract_racf_structure(
        circuit,
        direct_cut_mode=direct_cut_mode,
        lift_lowered_3q=lift_lowered_3q,
        consolidate_background_2q=consolidate_background_2q,
    )
    lower, upper = _capacities(structure.num_qubits, num_fragments, lower_capacities, upper_capacities)
    partitions = _iter_feasible_partitions(structure.num_qubits, num_fragments, lower, upper)
    best_obj = float("inf")
    best_part: tuple[int, ...] = ()
    best_cands: tuple[int, ...] = ()

    for part in partitions:
        bg_cost = sum(
            w for (u, v), w in structure.background_edge_weights.items() if part[u] != part[v]
        )
        chosen: list[int] = []
        mq_cost = 0.0
        loads = [part.count(k) for k in range(num_fragments)]
        for spec in structure.multi_qubit_gates:
            spanned_set = {part[q] for q in spec.qubits}
            spanned = len(spanned_set)
            best_g_cost = float("inf")
            best_d_idx = 0
            for d_idx, cand in enumerate(spec.candidates):
                if cand.kind == "2q_lowering":
                    c_cost = sum(w for (u, v), w in cand.edge_log_weights if part[u] != part[v])
                else:
                    anc = int(cand.ancillas_required)
                    c_cost = cand.direct_log_cost(_gate_counts(spec.qubits, part))
                    if c_cost is None:
                        continue
                    if cand.kind == "and_ancilla":
                        hosts = _and_host_fragments(spec.qubits, part) if spanned > 1 else set()
                        if count_ancillas_in_capacity and any(loads[k] + anc > upper[k] for k in hosts):
                            continue
                    elif (
                        count_ancillas_in_capacity
                        and spanned > 1
                        and anc > 0
                        and not any(loads[k] + anc <= upper[k] for k in spanned_set)
                    ):
                        continue
                if c_cost < best_g_cost:
                    best_g_cost = c_cost
                    best_d_idx = d_idx
            chosen.append(best_d_idx)
            mq_cost += best_g_cost
        total = bg_cost + mq_cost
        if total < best_obj:
            best_obj = total
            best_part = part
            best_cands = tuple(chosen)

    return best_obj, best_part, best_cands
