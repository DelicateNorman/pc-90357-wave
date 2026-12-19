"""Finite-window checks only. Uses physical velocities and the full pulse coefficient."""

import numpy as np
from scipy.integrate import solve_ivp


def split(k, h, N, drop=False):
    s = np.sinh(k)
    ind = np.arange(-N, N + 1)
    m = len(ind)

    def rhs(t, y):
        u, v = y.reshape(2, m, 2 * m)
        V = (1 + (s / np.cosh(k * ind - s * t)) ** 2)[:, None]
        G = V * u
        w = -2 * G - h * (u if drop else G)
        w[1:] += G[:-1]
        w[:-1] += G[1:]
        return np.stack((v, w)).ravel()

    sol = solve_ivp(
        rhs, (0, k / s), np.eye(2 * m).ravel(), rtol=2e-13, atol=2e-15, method="DOP853"
    )
    assert sol.success
    U = sol.y[:, -1].reshape(2, m, 2, m)
    M = np.zeros_like(U)
    M[:, :-1] = U[:, 1:]
    e = np.linalg.eigvals(M.reshape(2 * m, 2 * m))
    pair = e[np.argsort(abs(e - 1))[:2]]
    assert max(abs(pair - 1)) < 0.03 and abs(pair.sum().imag) < 1e-8
    return np.array([(pair.imag**2).mean() / h, (1 - abs(pair).mean()) / h])


for k in [0.6, 1.5, 3, 7, 13]:
    N = max(7, int(np.ceil(16 / k)))
    target = np.array([(k / np.tanh(k) - 1) / 3, 1 / (3 * np.tanh(k))])
    H = 1e-5
    approx = []
    for n in [N, N + 3]:
        a = split(k, H, n)
        b = split(k, 2 * H, n)
        approx.append(2 * a - b)
    gap = max(abs(approx[1] - target))
    diff = max(abs(approx[0] - approx[1]))
    control = max(abs(split(k, H, N + 3, True) - target))
    print(k, N, target, "error", gap, "window", diff, "control", control, flush=True)
    assert gap < 3e-5 and diff < 4e-5 and control > 0.0001
