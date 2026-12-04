# KIT-316, coordinator question 6 (2026-12-05): why the transcriptomics module journey (automatic grid, k = 2) prints a
# D7 noise term of 1.00 beside D3's 0.65. Pure Python (no package), on the stored synthetic corpus
# tests/testdata/mci/fx/transcriptomics/trx_screen: the filter, TMM log-CPM, D3's patterns, RUVSeq::RUVs by its matrix
# formulas on raw and on upper-quartile counts, and D7's two fits. The grid ranks its controls by edgeR's QL test; an
# ordinary F test stands in for it here (two different tenths of the ranking give the same reading).
# Usage: python3 -I d7-noise-reproduction.py <corpus directory>
import math, sys
d = sys.argv[1]
rows = [l.rstrip("\n").split("\t") for l in open(d + "/counts.tsv")]
hdr = rows[0][2:]; genes = [r[0] for r in rows[1:]]
C = [[float(x) for x in r[2:]] for r in rows[1:]]
des = [l.split("\t") for l in open(d + "/design_matrix.tab").read().strip().split("\n")][1:]
runs = [r[0] for r in des]; grp = {r[0]: r[1] for r in des}
idx = [hdr.index(r) for r in runs]                      # design order
C = [[row[i] for i in idx] for row in C]
g = [grp[r] for r in runs]; n = len(runs); levels = sorted(set(g))
def med(v):
    v = sorted(v); m = len(v)
    return v[m // 2] if m % 2 else 0.5 * (v[m // 2 - 1] + v[m // 2])
def quantile(v, p):                                     # R type 7
    v = sorted(v); h = (len(v) - 1) * p; lo = int(math.floor(h)); hi = min(lo + 1, len(v) - 1)
    return v[lo] + (h - lo) * (v[hi] - v[lo])
def tmm(C):
    lib = [sum(r[j] for r in C) for j in range(n)]
    nz = [r for r in C if sum(r) > 0]
    f75 = [quantile([r[j] / lib[j] for r in nz], 0.75) for j in range(n)]
    mean75 = sum(f75) / n
    ref = min(range(n), key=lambda j: abs(f75[j] - mean75))
    out = []
    for j in range(n):
        M = []; A = []; V = []
        for r in nz:
            o, rf = r[j], r[ref]
            if o == 0 or rf == 0: continue
            lo = math.log2(o / lib[j]); lr = math.log2(rf / lib[ref])
            m = lo - lr; a = 0.5 * (lo + lr)
            if a <= -1e10: continue
            M.append(m); A.append(a); V.append((lib[j] - o) / lib[j] / o + (lib[ref] - rf) / lib[ref] / rf)
        if max(abs(x) for x in M) < 1e-6: out.append(1.0); continue
        k = len(M); loL = math.floor(k * 0.3) + 1; hiL = k + 1 - loL; loS = math.floor(k * 0.05) + 1; hiS = k + 1 - loS
        def rank(v):
            o = sorted(range(k), key=lambda i: v[i]); r = [0.0] * k
            i = 0
            while i < k:
                j2 = i
                while j2 + 1 < k and v[o[j2 + 1]] == v[o[i]]: j2 += 1
                for t in range(i, j2 + 1): r[o[t]] = (i + j2) / 2 + 1
                i = j2 + 1
            return r
        rM = rank(M); rA = rank(A)
        keep = [i for i in range(k) if loL <= rM[i] <= hiL and loS <= rA[i] <= hiS]
        out.append(2 ** (sum(M[i] / V[i] for i in keep) / sum(1 / V[i] for i in keep)))
    gm = math.exp(sum(math.log(x) for x in out) / n)
    return lib, [x / gm for x in out]
lib, nf = tmm(C)
eff = [lib[j] * nf[j] for j in range(n)]
minss = min(g.count(l) for l in levels)
cut = 10 / med(eff) * 1e6
keep = [i for i, r in enumerate(C) if sum(1 for j in range(n) if r[j] / eff[j] * 1e6 >= cut) >= minss - 1e-14 and sum(r) >= 15 - 1e-14]
F = [C[i] for i in keep]
def var(v): m = sum(v) / len(v); return sum((x - m) ** 2 for x in v) / (len(v) - 1)
F = [r for r in F if var(r) > 0]
print("genes kept", len(F), "(the journey reports 187)")
lib2, nf2 = tmm(F); eff2 = [lib2[j] * nf2[j] for j in range(n)]
ps = [2 * eff2[j] / (sum(eff2) / n) for j in range(n)]
L = [[math.log2((r[j] + ps[j]) / (eff2[j] + 2 * ps[j]) * 1e6) for j in range(n)] for r in F]
p = len(F)
# linear algebra helpers
def matmul(A, B): return [[sum(a * b for a, b in zip(r, c)) for c in zip(*B)] for r in A]
def T(A): return [list(c) for c in zip(*A)]
def solve(A, B):                                        # A square, B matrix
    m = len(A); M = [list(A[i]) + list(B[i]) for i in range(m)]
    for c in range(m):
        pv = max(range(c, m), key=lambda r: abs(M[r][c])); M[c], M[pv] = M[pv], M[c]
        for r in range(m):
            if r != c:
                f = M[r][c] / M[c][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [[M[i][m + j] / M[i][i] for j in range(len(B[0]))] for i in range(m)]
def resid(X, y):
    Xt = T(X); b = solve(matmul(Xt, X), [[sum(a * yy for a, yy in zip(col, y))] for col in Xt])
    return [y[i] - sum(X[i][j] * b[j][0] for j in range(len(b))) for i in range(len(y))]
def jacobi(S):
    m = len(S); A = [list(r) for r in S]; V = [[float(i == j) for j in range(m)] for i in range(m)]
    for sweep in range(100):
        off = sum(A[i][j] ** 2 for i in range(m) for j in range(m) if i != j)
        if off < 1e-22: break
        for pI in range(m):
            for q in range(pI + 1, m):
                if abs(A[pI][q]) < 1e-300: continue
                th = (A[q][q] - A[pI][pI]) / (2 * A[pI][q]); t = (1 if th >= 0 else -1) / (abs(th) + math.sqrt(th * th + 1))
                c = 1 / math.sqrt(t * t + 1); s = t * c
                for k in range(m):
                    a, b = A[k][pI], A[k][q]; A[k][pI], A[k][q] = c * a - s * b, s * a + c * b
                for k in range(m):
                    a, b = A[pI][k], A[q][k]; A[pI][k], A[q][k] = c * a - s * b, s * a + c * b
                for k in range(m):
                    a, b = V[k][pI], V[k][q]; V[k][pI], V[k][q] = c * a - s * b, s * a + c * b
    o = sorted(range(m), key=lambda i: -A[i][i])
    return [A[i][i] for i in o], [[V[k][i] for i in o] for k in range(m)]
Xg = [[float(g[i] == l) for l in levels] for i in range(n)]
nu0 = n - len(levels)
R = [resid(Xg, y) for y in L]                           # genes x samples residuals after the groups
# D3-like: patterns of the residual matrix (sample-space eigenvectors of R'R)
S = [[sum(R[k][i] * R[k][j] for k in range(p)) for j in range(n)] for i in range(n)]
ev, U = jacobi(S)
tot = sum(ev)
print("pattern shares %:", [round(100 * e / tot, 1) for e in ev[:5]], "(the journey's D3 sentence: 34.9, 26.1, 13.6)")
def noise_with(Wcols):                                  # median over genes of s1/s0 with extra sample-space columns
    k = len(Wcols); X1 = [Xg[i] + [w[i] for w in Wcols] for i in range(n)]; out = []
    for y in L:
        r0 = resid(Xg, y); r1 = resid(X1, y)
        out.append(math.sqrt(sum(x * x for x in r1) / (nu0 - k)) / math.sqrt(sum(x * x for x in r0) / nu0))
    return med(out)
def overlap(Wcols):                                     # sqrt of the contrast's unscaled variance ratio
    X1 = [Xg[i] + [w[i] for w in Wcols] for i in range(n)]
    def cv(X):
        inv = solve(matmul(T(X), X), [[float(i == j) for j in range(len(X[0]))] for i in range(len(X[0]))])
        return inv[0][0] + inv[1][1] - 2 * inv[0][1]
    return math.sqrt(cv(X1) / cv(Xg))
for k in (2, 3):
    print("leading %d patterns of the log-CPM residuals in the model: noise %.2f, overlap %.2f" % (k, noise_with([[U[i][j] for i in range(n)] for j in range(k)]), overlap([[U[i][j] for i in range(n)] for j in range(k)])))
# RUVs (RUVSeq, matrix method), replicate sets = groups
def ruvs(X, ctl, k):                                    # X genes x samples counts (already rounded), ctl gene indices
    Y = [[math.log(X[gi][j] + 1) for gi in range(len(X))] for j in range(n)]            # samples x genes
    D = []
    for l in levels:
        members = [j for j in range(n) if g[j] == l]
        mean = [sum(Y[j][gi] for j in members) / len(members) for gi in range(len(X))]
        for j in members: D.append([Y[j][gi] - mean[gi] for gi in range(len(X))])
    Sd = [[sum(a * b for a, b in zip(D[i], D[j])) for j in range(len(D))] for i in range(len(D))]
    e, Ud = jacobi(Sd)
    a = [[sum(Ud[i][kk] * D[i][gi] for i in range(len(D))) for gi in range(len(X))] for kk in range(k)]   # d * v'
    ac = [[a[kk][gi] for gi in ctl] for kk in range(k)]
    Yc = [[Y[j][gi] for gi in ctl] for j in range(n)]
    coef = T(solve(matmul(ac, T(ac)), ac))             # ctl x k
    return [[sum(Yc[j][c] * coef[c][kk] for c in range(len(ctl))) for j in range(n)] for kk in range(k)]   # k columns
def corr(a, b):
    ma = sum(a) / len(a); mb = sum(b) / len(b)
    return sum((x - ma) * (y - mb) for x, y in zip(a, b)) / math.sqrt(sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b))
def within(v):                                          # residual after the groups
    return resid(Xg, v)
# least significant genes by an ordinary F test of the groups on log-CPM (the run ranks by edgeR's QL test: approximate)
def fstat(y):
    r0 = resid([[1.0]] * n, y); r1 = resid(Xg, y)
    return (sum(x * x for x in r0) - sum(x * x for x in r1)) / (sum(x * x for x in r1) / nu0)
order = sorted(range(p), key=lambda i: fstat(L[i]))
loglib = [math.log(x) for x in lib2]
def report(label, counts, ctl, k=2):
    W = ruvs(counts, ctl, k)
    print(label)
    for kk in range(k):
        print("   W_%d: correlation with log library size %.3f; within groups %.3f; share of W_%d's within-group variation in the leading 4 log-CPM patterns %.2f" % (
            kk + 1, corr(W[kk], loglib), corr(within(W[kk]), within(loglib)), kk + 1,
            sum(sum(U[i][j] * within(W[kk])[i] for i in range(n)) ** 2 for j in range(4)) / sum(x * x for x in within(W[kk]))))
    print("   in the model on log-CPM: noise %.2f, overlap %.2f, product %.2f" % (noise_with(W), overlap(W), noise_with(W) * overlap(W)))
nctl = max(10, int(p * 0.10))
print("controls", nctl)
report("RUVs on the raw filtered counts, least significant 10 % as controls (the legacy grid's kernel, func_trx_ruv.R:150-155)", F, order[:nctl])
report("the same with the 10 % taken from another part of the ranking (robustness of the controls' choice)", F, order[nctl:2 * nctl])
def uq(Fm):                                             # EDASeq betweenLaneNormalization(which='upper', round=TRUE)
    q = [quantile([r[j] for r in Fm if sum(r) > 0], 0.75) for j in range(n)]
    mq = sum(q) / n
    return [[float(round(r[j] / q[j] * mq)) for j in range(n)] for r in Fm]
report("RUVs on upper-quartile counts, all genes as controls (the declared design, func_trx_ruv.R:372)", uq(F), list(range(p)))
report("RUVs on upper-quartile counts, the same least significant 10 %", uq(F), order[:nctl])
