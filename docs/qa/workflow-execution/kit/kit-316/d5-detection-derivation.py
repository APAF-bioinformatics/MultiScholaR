"""KIT-316 freeze, derivation (ii), the statistic itself: D5's share of controls with p < 0.05 and its rule-L level,
drawn from the classic generator's parameters (no simulator result is read): residual variance 0.25 / chisq(4), loading
variance 3 x the median residual variance (strength 3; tau = 0.473), factor score w = rho g + sqrt(1 - rho^2) e, changed
features +-1 log2. Two groups; the F test of two groups is the t test, so p < 0.05 when |cor(feature, split)| is above
the critical correlation. Rule L as R/func_ruv_diagnostics.R: at most 999 labelled arrangements enumerated, otherwise
999 drawn with the observed one; level = the smallest value at least 95 % of the arrangements do not exceed.
usage: d5_share.py <controls> <n per group> <rho> <orthogonal 0|1> <changed among the controls> <factor 0|1> <draws> <seed>"""
import itertools, math, random, sys
K, n, rho, orthogonal, changed, factor, draws, seed = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), sys.argv[4] == "1", int(sys.argv[5]), sys.argv[6] == "1", int(sys.argv[7]), int(sys.argv[8])
rng = random.Random(seed)
N = 2 * n
TCRIT = {10: 2.2281388519649385, 22: 2.0738730679040147}[N - 2]
RCRIT = TCRIT / math.sqrt(TCRIT ** 2 + N - 2)
MEDVAR = 0.25 / 3.3566939800333224           # d0 s0^2 / qchisq(0.5, 4)
TAU = math.sqrt(3 * MEDVAR)
enum = [tuple(c) for c in itertools.combinations(range(N), n)] if math.comb(N, n) <= 999 else None
hits = 0; shares = []; levels = []
for _ in range(draws):
    e = [rng.gauss(0, 1) for _ in range(N)]
    if orthogonal:
        m1 = sum(e[:n]) / n; m2 = sum(e[n:]) / n
        e = [x - m1 for x in e[:n]] + [x - m2 for x in e[n:]]
    m = sum(e) / N
    sd = math.sqrt(sum((x - m) ** 2 for x in e) / (N - 1))
    e = [(x - m) / sd for x in e]
    gs = math.sqrt(N / (N - 1.0))
    w = [rho * g / gs + math.sqrt(1 - rho ** 2) * ei for g, ei in zip([-1.0] * n + [1.0] * n, e)]
    rows = []
    for i in range(K):
        s = math.sqrt(0.25 / rng.gammavariate(2.0, 2.0))
        a = rng.gauss(0, TAU) if factor else 0.0
        effect = rng.choice((-1.0, 1.0)) if i < changed else 0.0
        x = [a * w[j] + s * rng.gauss(0, 1) + (effect if j >= n else 0.0) for j in range(N)]
        mean = sum(x) / N
        x = [v - mean for v in x]
        rows.append((x, RCRIT * math.sqrt(N * sum(v * v for v in x)) / 2.0))   # |2 sum_c x| > rcrit sqrt(N) |x|
    def share(c):
        return sum(1 for x, limit in rows if abs(sum(x[j] for j in c)) > limit) / K
    observed = share(tuple(range(n, N)))
    if enum is not None:
        values = [share(c) for c in enum]
    else:
        idx = list(range(N))
        values = [observed] + [share(rng.sample(idx, n)) for _ in range(999)]
    values.sort()
    level = values[(95 * len(values) + 99) // 100 - 1]
    hits += observed > level
    shares.append(observed); levels.append(level)
shares.sort(); levels.sort()
print("controls=%d n=%d rho=%.1f orthogonal=%s changed=%d factor=%s draws=%d: detection=%.3f median share=%.2f median level=%.2f" % (
    K, n, rho, orthogonal, changed, factor, draws, hits / draws, shares[draws // 2], levels[draws // 2]))
