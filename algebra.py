"""Verify the wall supersolution, far-field cancellation, polar Hessian and boundary subtraction."""

import sympy as s

x, y, r, q, m, n, h, v, a, b, X, Y, M = s.symbols(
    "x y r q m n h v a b X Y M", real=True
)


def zero(e):
    assert s.simplify(s.expand(e)) == 0


wall = s.tanh(y)
z = wall + y * s.diff(wall, y)
assert s.trigsimp(s.diff(z, y, 2).expand() - (6 * wall**2 - 2) * z + 4 * wall) == 0
nu = s.Rational(2, 3)
F = r**nu * s.cos(nu * x) / nu
G = s.cos(nu * x) / (2 * nu)
zero(G.diff(x) / r - r ** (-nu) * F.diff(x) / (2 * r))
zero(-(r ** (-nu)) * F.diff(r) / 2 + s.cos(nu * x) / (2 * r))
zero((F.diff(x) / r) ** 2 + F.diff(r) ** 2 - r ** (-nu))
print("wall comparison and cubic current checked")
e = ((m + h * a) ** 2 * (X + h * Y) ** 2 + q**2 * ((m + h * a) ** 2 - 1) ** 2) / 2
zero(
    e.diff(h, 2).subs(h, 0)
    - (a**2 * X**2 + 4 * m * a * X * Y + m * m * Y**2 + (6 * m * m - 2) * q * q * a * a)
)
zero(
    (m - n) * (m * (X + Y) ** 2 - n * X**2)
    + (m**2 * (X + Y) - n**2 * X) * Y
    - ((m - n) ** 2 * X**2 + (3 * m + n) * (m - n) * X * Y + m * (2 * m - n) * Y**2)
)
print("polar Hessian and subtraction identity checked")
p = s.Function("p")(x)
osc = s.exp(s.I * M * (x + s.I * y))
field = (p + s.I * y * p.diff(x)) * osc
zero(
    (field.diff(x, 2) + field.diff(y, 2)) / osc
    - (p.diff(x, 2) + s.I * y * p.diff(x, 3) - 2 * M * y * p.diff(x, 2))
)
print("outer arc Laplacian checked")
