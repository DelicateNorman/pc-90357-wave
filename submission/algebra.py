import sympy as sp

t, r, A, L, d = sp.symbols("t r A L d")
D = lambda g: sp.expand(r * g + (1 - t**2) * g.diff(t))
f = A + t
g = D(D(f))
expr = D(D(g)) + (12 * (1 - t * t) - 4) * g + 24 * L * D(f) - 12 * d * f


def check(e):
    assert sp.factor(e) == 0


check(
    expr
    - (r**4 - 4 * r**2 + 24 * L * r - 12 * d) * f
    - 4 * (1 - t**2) * (3 * A * r**2 + 6 * L + r**3 + 2 * r)
)
R = r**4 - 4 * r**2 + 24 * L * r - 12 * d
for j in [-1, 1]:
    check(
        R.subs(L, -r * (r + j) * (r + 2 * j) / 6)
        + 3 * (4 * d + r**2 * (r + 2 * j) ** 2)
    )
q = sp.symbols("q")
B = sp.sqrt(1 + 2 * sp.I * q)
check(R.subs({r: -1 - B, L: sp.I * q * B / 3, d: q * q}))
check((sp.I * q * B / 3).series(q, 0, 3).removeO() - sp.I * q / 3 + q * q / 3)
print("limit pencil, both tail cancellations and split: exact")
x, b, c, s, h, a = sp.symbols("x b c s h a")
# Free symbol identity with x=cos(theta), s^2=c^2-1.
check(
    (a**2 - b**2 + 2 + h - 2 * c * x)
    - (a**2 - (c**2 - 1) + h + (c - x) ** 2 + 1 - x * x - b * b)
)
check((2 * c * x - 2) ** 2 + 4 * (c * c - 1) * (1 - x * x) - 4 * (c - x) ** 2)
print("weighted free identities: exact")
D0 = -4 * s * s
I = -4 * s**3 / 3
check(-4 * c * I / D0**2 + 4 * s * c / D0 + 2 * c / (3 * s))
check(-(h * c - s) * I / (s**2 * D0) + (h * c / s - 1) / 3)
print("sign of the Jordan splitting and modulus coefficient: exact")

# Differentiate the first-order chain at the nonlinear level.
u, v, um, up, vm, vp = sp.symbols("u v um up vm vp")
xt = u + v - 2 * c
yt = up + v - 2 * c
ymt = u + vm - 2 * c
xpt = up + vp - 2 * c
check(u * (xt - ymt) + v * (yt - xt) - (v * up - u * vm))
check(up * (xpt - yt) + v * (yt - xt) - (up * vp - u * v))
# Check the overlap formulas for the two independent time variations.
P, Q, S = sp.symbols("P Q S")
base = sp.Matrix([[0, D0], [-D0, 4 * c]])
Z = base.inv() * sp.Matrix([[-I, -P], [-P - 4 * s * c, -Q]])
J = sp.Matrix([[1, (h * c - s) / s**2], [0, 1]])
M = J * (sp.eye(2) + S * Z)
check(M.det().diff(S).subs(S, 0) + 2 * c / (3 * s))
check((M.trace() ** 2 - 4 * M.det()).diff(S).subs(S, 0) + 4 * (h * c / s - 1) / 3)
print("first order chain and compressed discriminant: exact")

t = sp.symbols("t")
for nu, dist, a, b0 in [
    (1 + t, t * (3 + t), 12, sp.Rational(13, 3)),
    (2 - t, t * (5 - t), 15, sp.Rational(2, 5)),
]:
    d = nu * (nu + 1)
    beta = -2 * sp.sin(sp.pi * nu) / sp.pi
    alpha = sp.cos(sp.pi * nu) - beta * (sp.EulerGamma + sp.digamma(nu + 1))
    threshold = (d + (2 - 2 * alpha) * (1 + 1 / d)) / beta
    check(sp.limit(threshold - a / dist, t, 0, dir="+") - b0)
print("both inverse edge constants exact")
