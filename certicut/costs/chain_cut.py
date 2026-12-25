"""1-norm of the ancilla-free chain cut of C^(m+n-1)P(alpha) split into m and n qubits.

With s = sin(alpha/2), kappa = cos(alpha/2), r = 2^m - 1 and c_m = 2(r - 1)/(3r),

    gamma = |s| (2 + c_m + c_n) + tau,

where tau is the smallest total variation of a signed measure over pairs of local rotation angles
(phi on the m side, psi on the n side) whose moments are

    E[(1, cos phi, sin phi)^T (1, cos psi, sin psi)] = [[1, kappa, s c_m], [kappa, 1, 0], [s c_n, 0, 0]].

tau has a closed form when m = 1 or n = 1; otherwise it is a linear program solved by column
generation with exact pricing. With ``adaptive=False`` every gate qubit is measured in every shot, so
no measurement depends on an earlier outcome; only the correction changes, to c_m = (r - 1)/r. The terms themselves are built in
``certicut.qiskit_bridge.zx_cut.chain_cut_terms``.
"""

from __future__ import annotations

from functools import lru_cache
from math import atan2, cos, hypot, pi, sin

import numpy as np
from scipy.optimize import linprog, minimize_scalar

RotationMeasure = tuple[tuple[float, float, float], ...]  # (weight, phi, psi)


def chain_correction(k: int, adaptive: bool = True) -> float:
    """c_k = 2(r - 1)/(3r) with r = 2^k - 1: the weight of the unitary correction to the chain.

    (r - 1)/r if all k qubits are always measured (``adaptive=False``).
    """
    if k < 1:
        raise ValueError("both sides of the cut need at least one qubit")
    r = 2**k - 1
    return (2.0 / 3.0 if adaptive else 1.0) * (r - 1) / r


def _single_qubit_side_measure(s: float, kappa: float, c: float) -> list[tuple[float, float, float]]:
    """Optimal measure when the n side holds one qubit; phi is 0 or pi."""
    out = []
    for phi, x in ((0.0, 1.0 + kappa), (pi, -(1.0 - kappa))):
        total = hypot(x, s * c) / 2.0
        psi = atan2(s * c, x)
        out += [((total + abs(x) / 2.0) / 2.0, phi, psi), (-(total - abs(x) / 2.0) / 2.0, phi, psi + pi)]
    return out


def _solve_one_norm(columns: np.ndarray, moments: np.ndarray):
    """min sum |w| with columns @ w = moments, at the tightest HiGHS tolerance that solves."""
    for tolerance in (1e-10, 1e-9, 1e-8):
        for method in ("highs-ds", "highs-ipm", "highs"):
            res = linprog(
                np.ones(2 * columns.shape[1]),
                A_eq=np.hstack([columns, -columns]),
                b_eq=moments,
                bounds=(0, None),
                method=method,
                options={"primal_feasibility_tolerance": tolerance, "dual_feasibility_tolerance": tolerance},
            )
            if res.status == 0:
                return res
    raise RuntimeError(res.message)


def largest_dual_value(dual: np.ndarray) -> float:
    """max over all (phi, psi) of |u(phi)^T dual u(psi)|, with u(t) = (1, cos t, sin t).

    For fixed phi the maximum over psi is |v0| + |(v1, v2)| with v = u(phi)^T dual. A maximum over phi is a
    stationary point, and these satisfy v0'^2 (v1^2 + v2^2) = (v1 v1' + v2 v2')^2, a trigonometric
    polynomial of degree 4. Its zeros are roots of a polynomial of degree 8 in exp(i phi), so no
    maximum can hide between the points of a grid.
    """
    # Laurent coefficients of v_j in z = exp(i phi), for powers -1, 0, 1, and of the derivatives
    v = [np.array([(b + 1j * c) / 2, a, (b - 1j * c) / 2]) for a, b, c in dual.T]
    d = [w * np.array([-1j, 0, 1j]) for w in v]
    mul = np.convolve
    inner = mul(v[1], d[1]) + mul(v[2], d[2])
    poly = mul(mul(d[0], d[0]), mul(v[1], v[1]) + mul(v[2], v[2])) - mul(inner, inner)
    angles = [np.arange(8) * pi / 4]
    if np.abs(poly).max() > 1e-14:
        angles.append(np.angle(np.roots(poly[::-1])))
    phi = np.concatenate(angles)
    w = np.stack([np.ones_like(phi), np.cos(phi), np.sin(phi)], axis=1) @ dual
    return float((np.abs(w[:, 0]) + np.hypot(w[:, 1], w[:, 2])).max())


def _linear_program_measure(
    s: float, kappa: float, c_m: float, c_n: float, bounds: list[float] | None = None
) -> list[tuple[float, float, float]]:
    """Optimal measure; ``bounds`` receives a lower bound on tau that holds over all angle pairs."""
    moments = np.array([[1.0, kappa, s * c_m], [kappa, 1.0, 0.0], [s * c_n, 0.0, 0.0]])
    start = np.arange(12) * (2.0 * pi / 12)
    points = [(float(p), float(q)) for p in start for q in start]
    step = 2.0 * pi / 720
    fine = np.arange(720) * step
    u_fine = np.stack([np.ones_like(fine), np.cos(fine), np.sin(fine)], axis=1)

    def atom(p: float, q: float) -> np.ndarray:
        return np.outer([1.0, cos(p), sin(p)], [1.0, cos(q), sin(q)]).ravel()

    for _ in range(100):
        columns = np.array([atom(p, q) for p, q in points]).T
        res = _solve_one_norm(columns, moments.ravel())
        dual = res.eqlin.marginals.reshape(3, 3)
        # exact best psi for each phi: max |v0 + v1 cos psi + v2 sin psi| = |v0| + |(v1, v2)|
        v = u_fine @ dual
        score = np.abs(v[:, 0]) + np.hypot(v[:, 1], v[:, 2])
        near = (score >= np.roll(score, 1)) & (score >= np.roll(score, -1)) & (score > 1.0 - 1e-3)

        def price(phi: float) -> float:
            w = np.array([1.0, cos(phi), sin(phi)]) @ dual
            return -(abs(w[0]) + hypot(w[1], w[2]))

        added = 0
        for k in np.flatnonzero(near):  # refine each peak off the grid before judging it
            found = minimize_scalar(price, bounds=(fine[k] - step, fine[k] + step), method="bounded", options={"xatol": 1e-12})
            if -found.fun <= 1.0 + 1e-9:
                continue
            w = np.array([1.0, cos(found.x), sin(found.x)]) @ dual
            sign = 1.0 if w[0] >= 0 else -1.0
            phi, psi = float(found.x), float(atan2(sign * w[2], sign * w[1]))
            if any(cos(phi - p) > 1.0 - 1e-12 and cos(psi - q) > 1.0 - 1e-12 for p, q in points):
                continue  # already a column: adding it again only makes the program degenerate
            points.append((phi, psi))
            added += 1
        if not added:
            break
    if bounds is not None:
        bounds.append(float((dual * moments).sum()) / max(1.0, largest_dual_value(dual)))
    weights = res.x[: len(points)] - res.x[len(points) :]
    return [(float(w), p, q) for w, (p, q) in zip(weights, points) if abs(w) > 1e-11]


@lru_cache(maxsize=None)
def rotation_measure(alpha: float, m: int, n: int, method: str = "auto", adaptive: bool = True) -> RotationMeasure:
    """Signed measure over (phi on the m side, psi on the n side); ``method="lp"`` forces the program."""
    s, kappa = sin(alpha / 2.0), cos(alpha / 2.0)
    c_m, c_n = chain_correction(m, adaptive), chain_correction(n, adaptive)
    if method == "auto" and n == 1:
        out = _single_qubit_side_measure(s, kappa, c_m)
    elif method == "auto" and m == 1:
        out = [(w, phi, psi) for w, psi, phi in _single_qubit_side_measure(s, kappa, c_n)]
    elif m >= n:
        out = _linear_program_measure(s, kappa, c_m, c_n)
    else:  # solve with the larger side first, so that gamma(m, n) == gamma(n, m) exactly
        out = [(w, phi, psi) for w, psi, phi in _linear_program_measure(s, kappa, c_n, c_m)]
    return tuple((w, phi, psi) for w, phi, psi in out if abs(w) > 1e-12)


def tau_bounds(alpha: float, m: int, n: int, adaptive: bool = True) -> tuple[float, float]:
    """(lower, upper) bound on tau from the linear program: a scaled dual solution and the measure found."""
    lower: list[float] = []
    m, n = max(m, n), min(m, n)
    measure = _linear_program_measure(
        sin(alpha / 2.0), cos(alpha / 2.0), chain_correction(m, adaptive), chain_correction(n, adaptive), lower
    )
    return lower[0], sum(abs(w) for w, _, _ in measure)


def chain_cut_gamma(alpha: float, m: int, n: int, adaptive: bool = True) -> float:
    """1-norm of the chain cut; Gamma = gamma^2."""
    weights = 2.0 + chain_correction(m, adaptive) + chain_correction(n, adaptive)
    measure = rotation_measure(alpha, m, n, adaptive=adaptive)
    return abs(sin(alpha / 2.0)) * weights + sum(abs(w) for w, _, _ in measure)
