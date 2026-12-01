# KIT-303: Student-t arithmetic shared by the stage 1 read scripts (stdlib only, deterministic).
from math import lgamma, exp, log, sqrt


def _betacf(a, b, x):
    qab, qap, qam = a + b, a + 1, a - 1
    c, d = 1.0, 1 - qab * x / qap
    d = 1 / d
    h = d
    for m in range(1, 500):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1 / (1 + aa * d)
        c = 1 + aa / c
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1 / (1 + aa * d)
        c = 1 + aa / c
        de = d * c
        h *= de
        if abs(de - 1) < 1e-14:
            break
    return h


def _ibeta(a, b, x):
    bt = exp(lgamma(a + b) - lgamma(a) - lgamma(b) + a * log(x) + b * log(1 - x))
    if x < (a + 1) / (a + b + 2):
        return bt * _betacf(a, b, x) / a
    return 1 - bt * _betacf(b, a, 1 - x) / b


def tail2(c, nu):
    """P(|t_nu| > c)."""
    return _ibeta(nu / 2, 0.5, nu / (nu + c * c))


def crit(nu, alpha):
    lo, hi = 0.0, 5000.0
    for _ in range(100):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if tail2(m, nu) > alpha else (lo, m)
    return lo


def rate(d, k, alpha=0.05):
    """Unmoderated null rejection rate when k of d residual df were removed and the test ignores it."""
    if k <= 0:
        return alpha
    if d - k < 1:
        return None
    return tail2(crit(d, alpha) * sqrt((d - k) / d), d - k)


def b2(d, k, p):
    return (d - k) / d * (1 - k / p)
