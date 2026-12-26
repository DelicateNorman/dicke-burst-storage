"""Illustrate the delay mass and a ten-node approximation to the shifted pulses."""

import numpy as np
import matplotlib.pyplot as plt
from scipy.special import ellipk, ellipj
from scipy.optimize import brentq
from scipy.integrate import quad


def mass(l):
    return np.exp(-l / np.expm1(l)) * (-np.expm1(-l))


def g(x):
    return np.exp(-x - np.exp(-x))


L = brentq(lambda s: mass(s) - 0.5, 1, 2, xtol=1e-15)
lo = -np.log(L / np.expm1(L)) - L
hi = lo + L
A, B = np.exp(lo / 2), np.exp(hi / 2)
m = 1 - np.exp(-L)
J = ellipk(m)
gamma = np.pi * ellipk(1 - m) / J


def nodes(v):
    return 2 * np.log(B * ellipj((1 - v) * J, m)[2])


def direct(x):
    s = np.exp(x / 2)

    def fn(t):
        u = np.sqrt(A * A + (B * B - A * A) * np.sin(t) ** 2)
        return np.log(abs((u + s) / (u - s))) / u

    t = np.arcsin(np.sqrt((s * s - A * A) / (B * B - A * A)))
    return B / J * quad(fn, 0, np.pi / 2, points=[t], epsabs=3e-11, epsrel=3e-11)[0]


if __name__ == "__main__":
    xs = np.linspace(lo, hi, 7)[1:-1]
    print(
        "half-mass width",
        L,
        "maximum error",
        np.max(abs(np.array([direct(x) for x in xs]) - gamma)),
    )
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.4, 4.5), layout="constrained")
    ink = "#16304a"
    green = "#00685e"
    red = "#a44717"
    x = np.linspace(-3, 5, 900)
    d = 10
    y = nodes((np.arange(d) + 0.5) / d)
    a.plot(x, g(x), color=ink, lw=2)
    z = np.linspace(lo, hi, 1001)
    a.fill_between(z, 0, g(z), color=green, alpha=0.20)
    a.vlines([lo, hi], 0, g(lo), colors=green, lw=1.25, ls="--")
    a.text(
        (lo + hi) / 2, 0.118, "50%", color=green, weight="bold", ha="center", size=12
    )
    a.set_xlabel("Pulse center minus log N")
    a.set_ylabel("Limiting probability density")
    a.set_xlim(-3, 5)
    a.set_ylim(0, 0.40)
    z = np.linspace(lo, hi, 6001)
    val = abs(np.prod(np.tanh((z[:, None] - y) / 4), axis=1)) * np.exp(d * gamma)
    b.plot(z, val, color=green, lw=1.7)
    b.scatter(y, np.zeros_like(y), edgecolor="white", color=red, zorder=3, s=38)
    b.set_xlabel("Delay within the half-mass interval")
    b.set_ylabel(r"Kernel distance $\times\ e^{10\gamma}$")
    b.set_xlim(lo - 0.05, hi + 0.05)
    b.set_ylim(-0.13, 2.35)
    for q, title in zip(
        (a, b),
        (
            "A   Shortest interval for half the mass",
            "B   Ten pulse shifts and the kernel error",
        ),
    ):
        q.set_title(title, loc="left", color=ink, weight="bold", pad=13)
        q.tick_params(colors=ink)
        q.grid(alpha=0.15)
        q.spines[["top", "right"]].set_visible(False)
    fig.savefig("nodes.png", dpi=200)
