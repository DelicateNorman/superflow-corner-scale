"""Independent radial differences in physical coordinates. No conformal Laplacian."""

import numpy as np
from math import pi
from scipy.sparse import diags, kron, eye, bmat
from scipy.sparse.linalg import spsolve
from branch import run


def operators(R, n, m):
    dr = R / n
    angle = 1.5 * pi / m
    r = np.arange(1, n) * dr
    D1 = diags([-np.ones(n - 2), np.ones(n - 2)], [-1, 1], shape=(n - 1, n - 1)) / (
        2 * dr
    )
    D2 = (
        diags([np.ones(n - 2), -2 * np.ones(n - 1), np.ones(n - 2)], [-1, 0, 1]) / dr**2
    )
    angular = (
        diags([np.ones(m - 2), -2 * np.ones(m - 1), np.ones(m - 2)], [-1, 0, 1])
        / angle**2
    )
    L = kron(D2 + diags(1 / r) @ D1, eye(m - 1)) + kron(diags(1 / r**2), angular)
    return (L * 0.5).tocsc(), 0.5 * (dr**-2 + 1 / (2 * dr * r[-1]))


def physical(R, n, m, drive):
    L, _ = operators(2 * R, 2 * n, m)
    p = np.ones(L.shape[0])
    for _ in range(25):
        f = L @ p + (1 - p * p) * p
        if np.max(abs(f)) < 1e-10:
            break
        p -= spsolve(L + diags(1 - 3 * p * p), f)
    assert min(p) > 0 and np.max(abs(f)) < 1e-10
    L, c = operators(R, n, m)
    g = p[L.shape[0] : L.shape[0] + m - 1]
    u = p[: L.shape[0]].astype(complex)
    modes = np.cos(np.arange(1, m) * pi / m)
    outer = 1.5 * R ** (2 / 3) * modes
    phase = (np.arange(1, n)[:, None] / n) ** (2 / 3) * outer
    steps = 28
    for a in np.linspace(0, drive, steps + 1)[1:]:
        u *= np.exp(1j * drive / steps * phase.ravel())
        for _ in range(15):
            f = L @ u + (1 - abs(u) ** 2) * u
            f[-m + 1 :] += c * g * np.exp(1j * a * outer)
            if max(abs(f)) < 1.0e-10:
                break
            # linearize in the fields and their conjugates
            A = L + diags(1 - 2 * abs(u) ** 2)
            B = -diags(u * u)
            step = spsolve(
                bmat([[A, B], [B.conjugate(), A]], format="csc"),
                np.r_[f, f.conjugate()],
            )
            u -= step[: len(u)]
        assert max(abs(f)) < 1.0e-10
    return u.reshape(n - 1, m - 1)[n // 8 - 1, m // 2 - 1]


if __name__ == "__main__":
    for R, n, m in [(8, 32, 40), (8, 64, 80), (16, 48, 64), (16, 64, 96)]:
        u = physical(R, n, m, 0.7)
        v = run(R, n, m, drives=(0.7,))[-1].reshape(n - 1, m - 1)[
            n // 4 - 1, m // 2 - 1
        ]
        print(
            "bisector R/8",
            R,
            n,
            m,
            "physical",
            round(u.real, 9),
            "conformal",
            round(v.real, 9),
            "diff",
            round(abs(u - v), 9),
            flush=True,
        )
