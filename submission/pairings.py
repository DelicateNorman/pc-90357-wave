import mpmath as m


def pairing(k, t):
    s = m.sinh(k)
    C = m.cosh(k)

    def entry(n):
        x = k * n - s * t
        h = 1 / m.cosh(x) ** 2
        u = m.tanh(x)
        z = n - C * t
        return (-s * (1 + u), s * s * h, z * (1 + u), -C * (1 + u) - s * z * h)

    def wk(n):
        a, b, c, d = entry(n)
        g, h, i, j = (
            f + g - 2 * v for f, g, v in zip(entry(n - 1), entry(n + 1), [a, b, c, d])
        )
        return [a * h - b * g, a * j - b * i, c * h - d * g, c * j - d * i]

    J = int((m.mp.dps + 15) * 1.25 / k + 4)
    vals = list(zip(*(wk(n) for n in range(-J, J + 1))))
    return [m.fsum(z) for z in vals]


for prec in (36, 64):
    m.mp.dps = prec
    errs = []
    for k in map(m.mpf, ["0.15", "1", "4", "12.91"]):
        s = m.sinh(k)
        c = m.cosh(k)
        for offset in ("-0.5", "0", "0.2", "0.5"):
            q = pairing(k, m.mpf(offset) * k / s)
            err = max(
                abs(a - b) / max(1, abs(b))
                for a, b in zip(q, [0, -4 * s * s, 4 * s * s, 4 * c])
            )
            errs.append(err)
            assert err < m.mpf(10) ** (16 - prec)
            assert abs(q[3]) > 3
    print(
        "pairings",
        prec,
        "digits",
        len(errs),
        "cells; worst scaled residual",
        m.nstr(max(errs), 7),
    )
