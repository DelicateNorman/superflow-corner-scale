"""Continuation diagnostics. Finite matrices, not proof of continuum continuation."""

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve, splu
from math import pi


def grid(T, n, m):
    # Radius in the conformal upper half-disk is T; polar angle ranges from 0 to pi.
    h = T / n
    d = pi / m
    r = np.arange(1, n) * h
    j = np.arange(1, m) * d
    K = sp.diags(
        [-(r[:-1] + h / 2) / h**2, 2 * r / h**2, -(r[:-1] + h / 2) / h**2], [-1, 0, 1]
    )
    W = (
        sp.diags([-np.ones(m - 2), 2 * np.ones(m - 1), -np.ones(m - 2)], [-1, 0, 1])
        / d**2
    )
    A = sp.kron(K, sp.eye(m - 1)) + sp.kron(sp.diags(1 / r), W)
    V = 4.5 * np.repeat(r * r, m - 1)

    def rhs(values):
        b = np.zeros((n - 1, m - 1), dtype=values.dtype)
        b[-1, :] = (T - h / 2) / h**2 * values
        return b.ravel()

    return A.tocsc(), V, r, j, rhs


def rest(t, n, m, extension=2):
    A, V, r, j, _ = grid(extension * t, extension * n, m)
    u = np.ones_like(V)
    for _ in range(45):
        residual = A @ u - V * (1 - u * u) * u
        if np.max(abs(residual)) < 2e-9:
            break
        u -= spsolve(A + sp.diags(V * (3 * u * u - 1)), residual)
    assert np.min(u) > 0 and np.max(abs(residual)) < 2e-9
    return u.reshape(-1, m - 1)[:n, :]


def hessian(A, V, u):
    x, y = u.real, u.imag
    off = sp.diags(2 * V * x * y)
    dx = A + sp.diags(V * (3 * x * x + y * y - 1))
    dy = A + sp.diags(V * (x * x + 3 * y * y - 1))
    return sp.bmat([[dx, off], [off, dy]], format="csc")


def positive(A, V, u):
    H = hessian(A, V, u)
    factor = splu(
        H,
        permc_spec="MMD_AT_PLUS_A",
        diag_pivot_thresh=0.0,
        options={"SymmetricMode": True, "Equil": False},
    )
    if not np.array_equal(factor.perm_r, factor.perm_c):
        return "unknown"
    return "yes" if np.all(factor.U.diagonal() > 0) else "no"


def run(R, n, m, extension=2, drives=(0.2, 0.4, 0.6, 0.7, 0.74, 0.78)):
    t = R ** (2 / 3)
    U = rest(t, n, m, extension)
    A, V, r, j, rhs = grid(t, n, m)
    u = U[:-1].ravel().astype(complex)
    v = spsolve(
        A + sp.diags(V * (u.real**2 - 1)), rhs(U[-1] * 1.5 * t * np.cos(j))
    ).reshape(-1, m - 1)
    slope = 2 * (v @ np.sin(2 * j)) / (U[:-1] @ np.sin(j)) / r
    print(
        f"R {R} grid {n}x{m} extension {extension} apex estimates",
        slope[:3],
        flush=True,
    )
    last = 0.0
    for drive in drives:
        for a in np.linspace(last, drive, int(np.ceil((drive - last) / 0.04)) + 1)[1:]:
            phase = 1.5 * t * np.cos(j)
            b = rhs(U[-1] * np.exp(1j * a * phase))
            u *= np.exp(1j * (a - last) * 1.5 * (r[:, None] * np.cos(j)).ravel())
            last = a
            for _ in range(12):
                e = A @ u - V * (1 - abs(u) ** 2) * u - b
                if max(abs(e)) < 1.0e-9:
                    break
                step = spsolve(hessian(A, V, u), np.r_[e.real, e.imag])
                u -= step[: len(u)] + 1j * step[len(u) :]
            else:
                print("Newton stopped at", a, flush=True)
                return
        print(
            f"drive {drive} min quotient {min(abs(u) / U[:-1].ravel()):.8f} positive pivots {positive(A, V, u)} residual {max(abs(e)):.2g}",
            flush=True,
        )
    return A, V, u


if __name__ == "__main__":
    for R, n, m, e in [
        (8, 18, 24, 2),
        (8, 36, 48, 2),
        (16, 24, 48, 2),
        (16, 48, 96, 2),
        (16, 48, 96, 3),
        (32, 48, 96, 2),
        (32, 64, 128, 2),
    ]:
        run(R, n, m, e)
