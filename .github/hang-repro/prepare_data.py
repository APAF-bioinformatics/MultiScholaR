# Public stand-in for the tester's HYE100 set (which is internal, origin unconfirmed, and not fetched by any harness):
# PXD055981 (the KIT-160 gold-standard DIA set, the same three-species search FASTA, byte for byte the size of the
# tester's human_yeast_ecoli.fasta). Six runs: SPD 200, 15 ng, three of mix H1E_C (renamed A_1..A_3) and three of mix
# H1E_E (renamed B_1..B_3), every column of the report kept. Files are fetched from PRIDE by URL and checked against
# the sha256 pinned in the KIT-317 input manifest (docs/qa/workflow-execution/kit/kit-317/input-manifest.tsv, d666b660).
# usage: python3 -I prepare_data.py <download dir> <out dir>
import hashlib, os, re, sys, urllib.request

import pyarrow.compute as pc
import pyarrow.dataset as ds
import pyarrow.parquet as pq
import pyarrow as pa

BASE = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2025/12/PXD055981/"
FILES = [
    ("ultra-lfq-all-legacy.parquet", "957e14005db3fe386d5244bede20202558340935402baf56600b0531fc68faf0", 1229341213),
    ("human_canonical_uniprotkb_proteome_UP000005640_2023_12_16.fasta", "826a6ac22f37375bef8d41de13e9771fbb49d1dfecca8445709d888f54451612", 39640337),
    ("yeast_canonical_uniprotkb_proteome_UP000002311_2023_12_16.fasta", "a0bd5fc876510a3b8e6439d8c213b1720044e805e2beb484bb983e52ef4d9ba4", 3853617),
    ("Ecoli_canonical_uniprotkb_proteome_UP000000625_2023_12_16.fasta", "5c753e3f2f530e77264f3694712b7a917dd8d4a30d6ea20ecd966507212dda74", 1890883),
]
RUN = re.compile(r"^T20240509_LS_QPT015_4_([0-9]+)(?:[Ss][Pp][Dd])?_DIA_(15|3|1_5|075)_(H[1-4]E[-_][A-F])_"
                 r"([A-Za-z]+[0-9]+)-([A-Z])([0-9]+)_1_([0-9]+)(?:\.d)?$")

dl, out = sys.argv[1], sys.argv[2]
os.makedirs(dl, exist_ok=True)
os.makedirs(out, exist_ok=True)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


for name, digest, size in FILES:
    path = os.path.join(dl, name)
    if not (os.path.exists(path) and os.path.getsize(path) == size and sha256(path) == digest):
        for attempt in range(3):
            try:
                urllib.request.urlretrieve(BASE + name, path)
                break
            except Exception as error:  # a mechanics failure: retried, then raised
                print("download attempt", attempt + 1, "failed:", error, flush=True)
                if attempt == 2:
                    raise
    got = sha256(path)
    if os.path.getsize(path) != size or got != digest:
        sys.exit(f"{name}: size {os.path.getsize(path)} sha256 {got}, expected {size} {digest}")
    print("ok", name, size, flush=True)

with open(os.path.join(out, "human_yeast_ecoli.fasta"), "wb") as fasta:
    for name, _, _ in FILES[1:]:
        with open(os.path.join(dl, name), "rb") as part:
            fasta.write(part.read())
print("fasta bytes", os.path.getsize(os.path.join(out, "human_yeast_ecoli.fasta")), flush=True)

dataset = ds.dataset(os.path.join(dl, FILES[0][0]), format="parquet")
runs = sorted(set(dataset.to_table(columns=["Run"]).column("Run").to_pylist()))
cells = {}
for run in runs:
    m = RUN.match(run)
    if m and m.group(1) == "200" and m.group(2) == "15":
        cells.setdefault(m.group(3).replace("-", "_"), []).append((int(m.group(7)), run))
pick = {}
for mix, label in (("H1E_C", "A"), ("H1E_E", "B")):
    chosen = [r for _, r in sorted(cells.get(mix, []))[:3]]
    if len(chosen) != 3:
        sys.exit(f"mix {mix}: {len(chosen)} runs at SPD 200 / 15 ng")
    for i, r in enumerate(chosen, 1):
        pick[r] = f"{label}_{i}"
print("runs:", pick, flush=True)

table = dataset.to_table(filter=pc.field("Run").isin(list(pick)))
renamed = pa.array([pick[r] for r in table.column("Run").to_pylist()])
table = table.set_column(table.schema.get_field_index("Run"), "Run", renamed)
if "File.Name" in table.column_names:
    table = table.set_column(table.schema.get_field_index("File.Name"), "File.Name",
                             pa.array([f"D:\\Raw\\HR\\{r}.d" for r in renamed.to_pylist()]))
print("columns:", table.column_names, flush=True)
print("rows:", table.num_rows, "protein groups:", len(set(table.column("Protein.Group").to_pylist())), flush=True)
pq.write_table(table, os.path.join(out, "HR6-report.parquet"))
for name in os.listdir(out):
    print(name, os.path.getsize(os.path.join(out, name)), sha256(os.path.join(out, name)), flush=True)
