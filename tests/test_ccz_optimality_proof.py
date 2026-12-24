"""Check every step of the proof that no cheaper CCZ cut exists in the class of the chain cut (Appendix A)."""

from __future__ import annotations

import math
from fractions import Fraction

import numpy as np
import pytest

R = math.sqrt(97)
A = (1 + 4 / R) / 9
C = 1 - 5 * A / 2
B = (1 - C) / 3
D = 3 / R
TOL = 1e-9
E = np.diag([1.0, 1.0, 1.0, 0.0])
e = np.array([0, 0, 0, 1.0])


def unitary(rng: np.random.Generator, n: int, spread: float) -> np.ndarray:
    """Random unitary; a small spread keeps it near a random phased permutation, where the bounds are tight."""
    if spread == 0:
        q, r = np.linalg.qr(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))
        return q * (np.diag(r) / abs(np.diag(r)))
    h = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    w, v = np.linalg.eigh(h + h.conj().T)
    near = (v * np.exp(1j * spread * w)) @ v.conj().T
    phases = np.exp(1j * rng.choice([0, np.pi / 2, np.pi, -np.pi / 2, rng.uniform(0, 7)], size=n))
    return near @ (np.eye(n)[rng.permutation(n)] * phases)


def samples(count: int, seed: int):
    rng = np.random.default_rng(seed)
    for _ in range(count):
        spread = rng.choice([0, 0.01, 0.05, 0.2])
        yield unitary(rng, 4, spread), unitary(rng, 4, spread)


def parts(basis: np.ndarray, w: np.ndarray, groups: list[list[int]]) -> list[np.ndarray]:
    return [basis[:, g] @ basis[:, g].conj().T @ w for g in groups]


def tq(k: np.ndarray) -> tuple[complex, complex]:
    return np.trace(k @ E), k[3, 3]


def x_and_y(kraus: list[np.ndarray], signs: list[int]) -> tuple[float, float]:
    x = y = 0.0
    for k, s in zip(kraus, signs):
        t, q = tq(k)
        x += s * (A * abs(t) ** 2 - B * np.linalg.norm(E @ k @ E) ** 2 - C * abs(q) ** 2)
        y += s * (t * np.conj(q)).imag
    return x, y


def test_value_on_the_gate() -> None:
    k = np.diag([1, 1, 1, 1, 1, 1, 1, -1]).reshape(4, 2, 4, 2)  # two-qubit side, one-qubit side
    ee = np.arange(3)
    tp, tr_, qp, qr = (sum(k[i, 0, i, 0] for i in ee), sum(k[i, 1, i, 1] for i in ee), k[3, 0, 3, 0], k[3, 1, 3, 1])
    x5y6, x1y6, x4y6 = tp * tr_, sum(k[i, 0, j, 0] * k[i, 1, j, 1] for i in ee for j in ee), qp * qr
    x6y14 = tp * qp - tr_ * qr
    x7y7 = (tr_ * qp - tp * qr) / 2
    assert (x5y6, x1y6, x4y6, x6y14, x7y7) == (9, 3, -1, 6, 3)
    assert A * x5y6 - B * x1y6 - C * x4y6 + x6y14 / 6 + D * x7y7 == pytest.approx((22 + R) / 9, abs=1e-14)


def test_one_qubit_side() -> None:
    rng = np.random.default_rng(1)
    for _ in range(500):
        v, u = unitary(rng, 2, 0), unitary(rng, 2, 0)
        k = [np.outer(v[:, i], u[:, i].conj()) for i in range(2)]
        for signs in ((1, 1), (1, -1)):
            z = sum(s * m[0, 0] * np.conj(m[1, 1]) for s, m in zip(signs, k))
            diff = sum(s * (abs(m[0, 0]) ** 2 - abs(m[1, 1]) ** 2) for s, m in zip(signs, k))
            if signs == (1, 1):
                assert abs(diff) < TOL and abs(z) <= 1 + TOL
            else:
                assert abs(z) < TOL and abs(diff) <= 2 + TOL


def test_x6_is_at_most_three() -> None:
    for v, w in samples(400, 2):
        for groups in ([[0, 1, 2, 3]], [[0, 1], [2, 3]], [[0, 1], [2], [3]], [[0], [1], [2], [3]]):
            assert sum(abs(t) * abs(q) for t, q in map(tq, parts(v, w, groups))) <= 3 + TOL


def test_coupled_case_where_its_bounds_apply() -> None:
    """Case 3b needs h >= 0.9, which random unitaries rarely reach, so build it directly."""
    rng = np.random.default_rng(7)
    seen = 0
    for _ in range(6000):
        v = unitary(rng, 4, 0)
        nu = rng.uniform(0, 0.2) ** rng.choice([1, 3])
        e2 = np.sqrt(1 - nu) * e + np.sqrt(nu) * np.append(v[:3, 0] / np.linalg.norm(v[:3, 0]), 0)
        basis, _ = np.linalg.qr(np.column_stack([e2, *(v[:, i] for i in range(1, 4))]))
        order = basis[:, [2, 3, 0, 1]]
        h0 = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
        lam, z = np.linalg.eigh(h0 + h0.conj().T)
        w = (z * np.exp(1j * rng.uniform(0, 0.12) * lam)) @ z.conj().T
        block = np.eye(4, dtype=complex)
        block[:3, :3] = unitary(rng, 3, rng.choice([0, 0.05]))
        w = w @ block
        k = parts(order, w, [[0, 1], [2, 3]])
        (tp, qp), (tm, qm) = [tuple(map(abs, tq(m))) for m in k]
        x, y = x_and_y(k, [1, -1])
        assert x * x + D * D * y * y <= 1 + TOL
        if qm < 0.9 or x < 0:
            continue
        seen += 1
        p2 = order[:, 2:] @ order[:, 2:].conj().T
        n2 = 1 - np.linalg.norm(p2 @ e) ** 2
        r = n2 + 1 - qm**2 / (1 - n2)
        assert r <= 0.2 + TOL and x <= 3 * A - B + C - 0.19 * r + TOL and abs(y) <= 1 + r + TOL
    assert seen > 300


def test_equal_signs_average_to_coarser_operations() -> None:
    for v, w in samples(50, 3):
        fine = x_and_y(parts(v, w, [[0], [1], [2], [3]]), [1, 1, 1, -1])
        coarse = []
        for flip in (1, -1):
            u = np.eye(4) + (flip - 1) * np.outer(v[:, 1], v[:, 1].conj())
            coarse.append(x_and_y([u @ k for k in parts(v, w, [[0, 1], [2], [3]])], [1, 1, -1]))
        assert np.mean(coarse, axis=0) == pytest.approx(fine, abs=1e-12)


def test_no_measurement() -> None:
    for _, w in samples(1500, 4):
        t, q = tq(w)
        assert abs(t) <= 2 + abs(q) + TOL
        x, y = x_and_y([w], [1])
        assert x * x + D * D * y * y <= 1 + TOL


def test_three_against_one() -> None:
    for v, w in samples(3000, 5):
        k = parts(v, w, [[0, 1], [2], [3]])
        (t2, q2), (t1, q1), (t0, q0) = [tuple(map(abs, tq(m))) for m in k]
        assert t1 <= 1 - q1 + TOL and t2 <= 2 - q2 + TOL and t0 <= 1 - q0 + TOL and q0 + q1 + q2 <= 1 + TOL
        x, y = x_and_y(k, [1, 1, -1])
        s = 1 - q0
        assert x <= 1 - s * (2 * (C - B) - (B + C) * s) + TOL and abs(y) <= 3 * s - s * s + TOL
        mu, nu = np.linalg.norm(k[2] @ e) ** 2, np.linalg.norm(e @ k[2]) ** 2
        rho, tau = math.sqrt(max(0, (1 - mu) * (1 - nu))), max(t1, t2)
        assert -x <= 2 * B * (mu + nu) - (B + C) * mu * nu + (A + B + C) * rho**2 - A * tau**2 + TOL
        assert abs(y) <= rho * (tau + 1 - rho) + TOL
        assert x * x + D * D * y * y <= 1 + TOL


def test_two_against_two() -> None:
    for v, w in samples(4000, 6):
        k = parts(v, w, [[0, 1], [2, 3]])
        x, y = x_and_y(k, [1, -1])
        (tp, qp), (tm, qm) = tq(k[0]), tq(k[1])
        up, t, g0, h = abs(tp), abs(tm), abs(qp), abs(qm)
        mu, nu = np.linalg.norm(k[0] @ e) ** 2, np.linalg.norm(e @ k[0]) ** 2
        rho, g = math.sqrt(max(0, (1 - mu) * (1 - nu))), math.sqrt(mu * nu)
        assert x == pytest.approx(A * (up**2 - t**2) + 2 * B * (mu + nu - 1) + (B + C) * (h**2 - g0**2), abs=1e-9)
        assert up <= 1 + rho + TOL and t <= 1 + g + TOL and g0 <= g + TOL and h <= rho + TOL and g <= 1 - rho + TOL
        # the coupling between the two outcomes
        if nu < 1e-6 or nu > 1 - 1e-6:
            continue
        p1, p2 = (v[:, i] @ v[:, i].conj().T for i in ([0, 1], [2, 3]))
        e1, e2 = p1 @ e / math.sqrt(nu), p2 @ e / math.sqrt(1 - nu)
        m = math.sqrt(1 - nu) * e1 - math.sqrt(nu) * e2
        f1, f2 = (np.linalg.svd(q - np.outer(b, b.conj()))[0][:, 0] for q, b in ((p1, e1), (p2, e2)))
        el = lambda a, b: a.conj() @ w @ b  # noqa: E731
        assert tp == pytest.approx(el(f1, f1) + math.sqrt(1 - nu) * el(e1, m), abs=1e-7)
        assert tm == pytest.approx(el(f2, f2) - math.sqrt(nu) * el(e2, m), abs=1e-7)
        p, delta, omega = abs(el(e2, e)), abs(el(f2, e)), math.sqrt(max(0, 1 - abs(el(e2, e)) ** 2))
        assert h == pytest.approx(math.sqrt(1 - nu) * p, abs=1e-7) and 1 - mu == pytest.approx(p * p + delta**2, abs=1e-7)
        sigma = omega * (math.sqrt(nu) + delta)
        assert up <= min(2, 1 + t + sigma) + 1e-7
        assert up**2 - t**2 <= 3 + 2 * sigma + 1e-7
        r = nu + omega**2
        if h >= 0.9:
            assert r <= 0.2 + 1e-7
            assert x <= 3 * A - B + C - 0.19 * r + 1e-7 and abs(y) <= 1 + r + 1e-7
        assert x * x + D * D * y * y <= 1 + TOL


def test_printed_constants_with_exact_arithmetic() -> None:
    """The scalar constants of the proof, with sqrt(97) enclosed between two rationals."""
    lo, hi = Fraction(98488578, 10**7), Fraction(98488579, 10**7)
    assert lo**2 < 97 < hi**2

    def constants(r: Fraction):
        a = (1 + 4 / r) / 9
        c = 1 - 5 * a / 2
        return a, (1 - c) / 3, c, Fraction(9, 97)

    margin = Fraction(1, 10**5)  # far above the change of any expression over an interval of width 1e-7

    def below(f, bound: str) -> bool:
        return all(f(*constants(r)) < Fraction(bound) - margin for r in (lo, hi))

    def above(f, bound: str) -> bool:
        return all(f(*constants(r)) > Fraction(bound) + margin for r in (lo, hi))

    q = Fraction(9, 10)
    # case 1: u, its slope, and the lower bound on G'
    assert below(lambda a, b, c, dd: (4 * a - 2 * b) + (4 * a) ** 2 / (4 * (b + c - a)), "0.54")
    assert below(lambda a, b, c, dd: dd * (q * (2 + q)) ** 2, "0.64")
    assert below(lambda a, b, c, dd: 4 * a - 2 * b + 4 * a * q - (b + c - a) * q * q, "0.46")
    assert above(lambda a, b, c, dd: 4 * a - 2 * b, "0") and above(lambda a, b, c, dd: 9 * a - 1, "0")
    assert below(lambda a, b, c, dd: 4 * a - 2 * (b + c - a) * q, "0")
    assert above(lambda a, b, c, dd: 4 * a - 2 * (b + c - a), "-0.55")
    assert above(lambda a, b, c, dd: 4 * dd * q * (2 + q) * (1 + q), "0.51")
    # case 2
    assert below(lambda a, b, c, dd: a - b - c, "0") and below(lambda a, b, c, dd: 2 * (c - b), "1")
    assert above(lambda a, b, c, dd: (c - 3 * b) * (2 - c + 3 * b), "0.389")
    assert below(lambda a, b, c, dd: 4 * dd, "0.372")
    assert below(lambda a, b, c, dd: (a + b + c) ** 2 + dd, "0.9") and below(lambda a, b, c, dd: (b + c) ** 2 + dd, "0.9")
    assert below(lambda a, b, c, dd: (b + c - 3 * a) ** 2 + 4 * dd, "0.5")
    # case 3a: A at the ends of the convexity intervals, then the quadratic in T
    diagonal = lambda x: lambda a, b, c, dd: a * (1 + x) ** 2 + 2 * b * (1 - 2 * x) + (b + c) * x * x  # noqa: E731
    assert below(diagonal(Fraction(0)), "0.71") and below(diagonal(Fraction(7, 10)), "0.71")
    assert below(diagonal(q), "0.964") and below(lambda a, b, c, dd: 4 * a - 2 * b + (b + c) * q * q, "0.964")
    assert below(lambda a, b, c, dd: Fraction("0.71") ** 2 + dd * Fraction(9, 4), "0.72")
    big, tmax = Fraction("0.964"), Fraction("1.3")
    assert below(lambda a, b, c, dd: big**2 + dd * Fraction("0.51") ** 2, "0.954")
    assert below(lambda a, b, c, dd: 2 * dd * Fraction("0.51") * q, "0.086")
    assert below(lambda a, b, c, dd: -2 * big * a + a * a * tmax**2 + dd * q * q, "-0.184")
    assert Fraction("0.954") + Fraction("0.086") ** 2 / (4 * Fraction("0.184")) < Fraction("0.97")
    assert above(lambda a, b, c, dd: big - a * tmax**2, "0")
    # case 3b
    assert below(lambda a, b, c, dd: (3 * a - b + c) ** 2 + dd, "0.992")
    assert above(lambda a, b, c, dd: (c - b) - a - a * a / (2 * b) - (b + c) / 20, "0.19")
    assert below(lambda a, b, c, dd: (3 * a - b + c - Fraction(19, 500)) ** 2 + dd * Fraction(36, 25), "0.97")
