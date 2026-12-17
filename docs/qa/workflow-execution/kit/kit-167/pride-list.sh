#!/usr/bin/env bash
# KIT-167 V4 retrieval, step 1 (VAL-1136): ONE PRIDE Archive API call per accession to list the file locations of
# the files V4 reads. No file is fetched. Prints accession, file name, size, and the protocols the listing offers.
set -u
declare -A want=([PXD016840]="ResultsB36.xlsx" [PXD016672]="ResultsKPC2.xlsx" [PXD016504]="ResultsBPH2900.xlsx"
  [PXD016913]="ResultsHKU419.xlsx" [PXD020545]="Ecoli_B36_MQtxt.zip" [PXD020839]="Kpneumoniae_KPC2_MQtxt.zip"
  [PXD020791]="Saureus_BPH2900_MQtxt.zip" [PXD020863]="Spyogenes_HKU419_MQtxt.zip")
for acc in PXD016840 PXD016672 PXD016504 PXD016913 PXD020545 PXD020839 PXD020791 PXD020863; do
  f=${want[$acc]}
  url="https://www.ebi.ac.uk/pride/ws/archive/v2/projects/$acc/files?filter=fileName%3D%3D$f&pageSize=5"
  code=$(curl -sS -m 120 -D hdr.txt -o body.json -w '%{http_code}' -H 'Accept: application/json' -A 'data-fetch/1.0' "$url" 2>/dev/null || echo 000)
  ra=$(grep -i '^retry-after' hdr.txt 2>/dev/null | tr -d '\r' | head -1)
  echo "KIT167PRIDE $acc file=$f http=$code retry_after='${ra}'"
  if [ "$code" = 200 ]; then
    python3 - "$acc" <<'PY'
import json,sys
b=json.load(open('body.json'))
items=b if isinstance(b,list) else b.get('_embedded',{}).get('files',b.get('content',[]))
print("KIT167PRIDE %s listing_items=%d" % (sys.argv[1],len(items)))
for it in items:
    locs=[(l.get('name'),(l.get('value') or '')) for l in it.get('publicFileLocations',[])]
    print("KIT167PRIDE %s name=%s size=%s checksum=%s" % (sys.argv[1],it.get('fileName'),it.get('fileSizeBytes'),it.get('checksum')))
    for n,v in locs: print("KIT167PRIDE %s location %s %s" % (sys.argv[1],n,v))
PY
  fi
  sleep 20
done
echo "KIT167PRIDE done"
