#!/usr/bin/env python3
# Manifest of CPTAC-3 tumour methylation (EPIC beta values, GDC open access) for the TI-CH deconvolution replication.
# All CH carriers in the Buttigieg et al. CPTAC table with a primary-tumour EPIC beta file, plus up to 2 non-carriers per carrier matched on
# cancer type and sex, nearest age, without replacement. Queries the GDC catalogue (metadata only).
# Output: cptac3/manifest.tsv, cptac3/gdc_files.json
import csv, json, os, collections, urllib.request
T = {r['sample_id']: r for r in csv.DictReader(open(os.path.expanduser('~/bc_chip_local/public_data/buttigieg_2025/cptac_chip_patient_table.tsv')), delimiter='\t')}
ids = list(T); hits = []
for i in range(0, len(ids), 500):
    body = {"filters": {"op": "and", "content": [{"op": "in", "content": {"field": "cases.submitter_id", "value": ids[i:i+500]}}, {"op": "=", "content": {"field": "data_type", "value": "Methylation Beta Value"}},
            {"op": "=", "content": {"field": "cases.project.project_id", "value": "CPTAC-3"}}, {"op": "=", "content": {"field": "access", "value": "open"}}]},
            "fields": "file_id,file_name,file_size,platform,cases.submitter_id,cases.samples.submitter_id,cases.samples.sample_type,cases.samples.tissue_type", "size": 5000, "format": "JSON"}
    req = urllib.request.Request("https://api.gdc.cancer.gov/files", data=json.dumps(body).encode(), headers={"Content-Type": "application/json", "User-Agent": "python-urllib"})
    hits += json.load(urllib.request.urlopen(req, timeout=300))["data"]["hits"]
rows = [dict(case=h["cases"][0]["submitter_id"], sample=h["cases"][0]["samples"][0]["submitter_id"], type=h["cases"][0]["samples"][0].get("sample_type"), tissue=h["cases"][0]["samples"][0].get("tissue_type"), platform=h["platform"], size=h["file_size"], file_id=h["file_id"]) for h in hits]
json.dump(rows, open("cptac3/gdc_files.json", "w")); print("files:", len(rows), "| cases:", len({r['case'] for r in rows})); print(collections.Counter((r['platform'], r['type'], r['tissue']) for r in rows))
B = {}
for r in sorted(rows, key=lambda r: (r['platform'], r['sample'])):
    if r['type'] == 'Primary Tumor' and r['tissue'] in ('Tumor', None) and r['case'] not in B: B[r['case']] = r
age = lambda k: float(T[k]['age']) if T[k]['age'] not in ('', 'NA') else None
car = sorted(k for k in B if T[k]['chip_tumour'] in ('chip_tum', 'no_chip_tum')); pool = collections.defaultdict(list)
for k in sorted(B):
    if T[k]['chip_tumour'] == 'no_chip': pool[(T[k]['cancer_type'], T[k]['gender'])].append(k)
out, short = [], 0
for k in car:
    out.append((k, T[k]['chip_tumour'], '')); p = pool[(T[k]['cancer_type'], T[k]['gender'])]
    for _ in range(2):
        if not p: short += 1; break
        a = age(k); j = min(range(len(p)), key=lambda i: abs((age(p[i]) if age(p[i]) is not None else 1e3) - a) if a is not None else i); out.append((p.pop(j), 'no_chip', k))
with open('cptac3/manifest.tsv', 'w') as f:
    w = csv.writer(f, delimiter='\t'); w.writerow(['case', 'sample', 'file_id', 'size', 'platform', 'cancer_type', 'group', 'age', 'gender', 'dnmt3a', 'tet2', 'clone_size', 'matched_to'])
    for k, g, m in out: w.writerow([k, B[k]['sample'], B[k]['file_id'], B[k]['size'], B[k]['platform'], T[k]['cancer_type'], g, T[k]['age'], T[k]['gender'], T[k]['dnmt3a'], T[k]['tet2'], T[k]['clone_size'], m])
print("one tumour file per case:", len(B), "|", dict(collections.Counter(T[k]['chip_tumour'] for k in B)))
print("manifest:", dict(collections.Counter(g for _, g, _ in out)), "| files", len(out), "| GB", round(sum(B[k]['size'] for k, _, _ in out) / 1e9, 1), "| control slots unfilled:", short)
print("TI-CH by cancer type:", dict(collections.Counter(T[k]['cancer_type'] for k in car if T[k]['chip_tumour'] == 'chip_tum')), "| DNMT3A TI-CH", sum(T[k]['dnmt3a'] == 'dnmt3a' and T[k]['chip_tumour'] == 'chip_tum' for k in car), "| TET2 TI-CH", sum(T[k]['tet2'] == 'tet2' and T[k]['chip_tumour'] == 'chip_tum' for k in car))
print("platform in manifest:", dict(collections.Counter(B[k]['platform'] for k, _, _ in out)))
