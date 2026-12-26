"""Outward intervals for the shortest half-mass length and the capacity coefficient."""

from flint import arb as R, ctx

ctx.prec = 170


def need(test):
    if not test:
        raise ArithmeticError


def mass(l):
    return (-l / l.expm1()).exp() * (1 - (-l).exp())


lo = R(1482399197615093) / 10**15
hi = lo + R(1) / 10**15
need(mass(lo) < R(1) / 2 < mass(hi))
L = lo.union(hi)
right = -(L / L.expm1()).log()
left = right - L


def cdf(z):
    return (-(-z).exp()).exp()


def density(z):
    return cdf(z) * (-z).exp()


need(left < R(0) < right and (cdf(right) - cdf(left)).contains(R(1) / 2))
need(density(left).overlaps(density(right)))
print("endpoints", left.str(14), right.str(14))
r = (-L / 2).exp()


def K(m):
    return R.pi() / (2 * R(1).agm((1 - m * m).sqrt()))


g = R.pi() * K(r) / K((1 - r * r).sqrt())
c = 1 / (2 * g)
need(R(".20919272268") < c < R(".20919272269"))
print("shortest half-mass interval width", L.str(16))
print("capacity exponent", g.str(14))
print("mode coefficient", c.str(14))
