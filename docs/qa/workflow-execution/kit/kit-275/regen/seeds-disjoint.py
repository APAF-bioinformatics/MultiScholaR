# KIT-275 R3: the rehearsal R3-L1's seeds (r = 9801 to 9803, every cell and scenario) are disjoint from every seed any earlier step used, with ONE declared exception: r = 2001
# (one counted seed per design, R3.5 (v), audit O4's four conditions), which is by design a seed of r2.1's counted run and of the counted regeneration itself. Standard library
# only: python3 -I seeds-disjoint.py; exits 1 when a seed other than the declared exception is shared. No random draws. Streams as pilot/seeds-disjoint.py (sim-k275.R, ticket 5.3).
import sys
def generator(c, s, r): return 275000000 + 100000 * c + 10000 * s + r
def planting(c, r): return 276000000 + 100000 * c + r
def bootstrap(c, t): return 277000000 + 100 * c + t
def seeds_of(r_values, cells=range(0, 12), scenarios=range(1, 7), label=""):
    out = {}
    for c in cells:
        for r in r_values:
            for s in scenarios: out.setdefault(generator(c, s, r), []).append("%s generator c=%d s=%d r=%d" % (label, c, s, r))
            out.setdefault(planting(c, r), []).append("%s planting c=%d r=%d" % (label, c, r))
    return out
def pool(*ds):
    out = {}
    for d in ds:
        for k, v in d.items(): out.setdefault(k, []).extend(v)
    return out
earlier = pool(seeds_of(range(1, 201), label="r1"), seeds_of([9101, 9102, 9103, 9201, 9202], label="r1 L1/smoke/prove"), seeds_of(range(9501, 9551), label="diagnostic"),
               seeds_of(range(9601, 9651), label="pilot"), seeds_of(range(9701, 9704), label="L1-r2"), seeds_of(range(2001, 2201), label="r2.1 counted"))
for c in range(0, 12):
    for t in range(0, 200): earlier.setdefault(bootstrap(c, t), []).append("bootstrap c=%d t=%d" % (c, t))
rehearsal = seeds_of(range(9801, 9804), cells=(1, 2, 3), scenarios=(2,), label="R3-L1 rehearsal")   # D3, D4, D6 (tier D and tier K use the same cells), N1
exception = seeds_of([2001], cells=(1, 2, 3), scenarios=(2,), label="R3-L1 gate seed r=2001")
shared = sorted(set(rehearsal) & set(earlier))
for seed in shared[:10]: print("  shared %d: %s; earlier %s" % (seed, rehearsal[seed], earlier[seed]))
print("R3-L1 rehearsal seeds (r 9801 to 9803; c = 1, 2, 3; s = 2): %d seeds; shared with every earlier range (r1, diagnostic, pilot, L1-r2, r2.1 counted 2001 to 2200, the bootstrap band): %d" % (len(rehearsal), len(shared)))
ex_shared = sorted(set(exception) & set(earlier))
only_counted = all(all("r2.1 counted" in e for e in earlier[s]) for s in ex_shared)
print("the ONE declared exception r = 2001 (one counted seed per design; O4): %d seeds, all of them seeds of r2.1's counted run and of the counted regeneration: %s" % (len(exception), only_counted and len(ex_shared) == len(exception)))
assert not (set(range(9801, 9804)) & (set(range(1, 201)) | {9101, 9102, 9103, 9201, 9202} | set(range(9501, 9551)) | set(range(9601, 9651)) | {9701, 9702, 9703} | set(range(2001, 2201))))
sys.exit(1 if shared or not (only_counted and len(ex_shared) == len(exception)) else 0)
