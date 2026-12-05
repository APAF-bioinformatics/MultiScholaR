# KIT-292 B1: the pre-send read of X1 (the replay of A0 against KIT-188's NO rows and of OR against its OR rows), a stdlib replica of score-k292.R's X1
# (same exact as-character comparison, NA matching, the DROP columns of KIT-188's E5_DROP). Run: python3 -I x1-replica.py <repo root>
import csv, gzip, glob, re, collections, sys
csv.field_size_limit(10**9)
root = sys.argv[1]
O = root + '/docs/qa/workflow-execution/kit/kit-292/counted/b1/rows/'
K = root + '/docs/qa/workflow-execution/kit/kit-188/counted/rows'
def rd(f): return list(csv.DictReader(gzip.open(f, 'rt'), delimiter='\t'))
DROP = set("job seconds warnings warning_classes smoke arm n_common s5 gross1_common or_gross1_common mamp_sigma_min mamp_e_max mamp_planted_share mamp_slope mamp_cf_n mamp_cf_singular mamp_cf_log10kappa mdf_null05 mdf_null05_reduced mdf_df_le_k mdf_tested".split())
for cell in ['L64', 'M168']:
    mine = [r for r in rd(O + f'l-{cell}-1-20.tsv.gz') if r['scoreset'] == 'T' and r['scenario'] == 'E0']
    k = []
    for f in glob.glob(K + '/*/*.gz'):
        if 'deciding' in f and re.search(rf'(^|/)(l|part)-{cell}-', f):
            k += [r for r in rd(f) if r['job'] == 'deciding' and r['cell'] == cell and r['scoreset'] == 'T' and r['scenario'] == 'E0' and r['arm'] in ('NO', 'OR') and int(r['rep']) <= 20]
    key = lambda r: (r['scenario'], r['mask'], r['rep'], r['assay'], r['contrast'])
    for a, b in (('A0', 'NO'), ('OR', 'OR')):
        A = {key(r): r for r in mine if r['arm'] == a}; B = {key(r): r for r in k if r['arm'] == b}
        common = set(A) & set(B)
        cols = [c for c in A[next(iter(A))] if c in B[next(iter(B))] and c not in DROP]
        diff = collections.Counter()
        for q in common:
            for c in cols:
                if A[q][c] != B[q][c]: diff[c] += 1
        print(cell, a, 'vs KIT-188', b, 'mine', len(A), 'k188', len(B), 'compared', len(common), 'cols', len(cols), 'differ', dict(diff))
