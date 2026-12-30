#!/usr/bin/env python3
# Manifest of TCGA 450K tumour methylation files for the TI-CH deconvolution analysis.
# All CH carriers with a 450K tumour file, plus 2 non-carriers per carrier matched on cancer type and sex, nearest age, without replacement.
# Inputs: Buttigieg et al. TCGA CH table; pancan/gdc_450k_one_per_case.json (GDC catalogue query, one open-access file per person).
# Output: pancan/manifest.tsv (case, sample, file_id, size, cancer_type, group, age, gender, dnmt3a, tet2, clone_size, matched_to)
import csv, json, os, collections
T = {r['sample_id']: r for r in csv.DictReader(open(os.path.expanduser('~/bc_chip_local/public_data/buttigieg_2025/tcga_chip_patient_table.tsv')), delimiter='\t')}
B = json.load(open('pancan/gdc_450k_one_per_case.json'))
age = lambda k: float(T[k]['age']) if T[k]['age'] not in ('', 'NA') else None
car = sorted(k for k in B if T[k]['chip_tumour'] in ('chip_tum', 'no_chip_tum'))
pool = collections.defaultdict(list)
for k in sorted(B):
    if T[k]['chip_tumour'] == 'no_chip': pool[(T[k]['cancer_type'], T[k]['gender'])].append(k)
rows, short = [], 0
for k in car:
    rows.append((k, T[k]['chip_tumour'], ''))
    p = pool[(T[k]['cancer_type'], T[k]['gender'])]
    for _ in range(2):
        if not p: short += 1; break
        a = age(k); j = min(range(len(p)), key=lambda i: abs((age(p[i]) if age(p[i]) is not None else 1e3) - a) if a is not None else i)
        rows.append((p.pop(j), 'no_chip', k))
with open('pancan/manifest.tsv', 'w') as f:
    w = csv.writer(f, delimiter='\t'); w.writerow(['case', 'sample', 'file_id', 'size', 'cancer_type', 'group', 'age', 'gender', 'dnmt3a', 'tet2', 'clone_size', 'matched_to'])
    for k, g, m in rows: w.writerow([k, B[k]['sample'], B[k]['file_id'], B[k]['size'], T[k]['cancer_type'], g, T[k]['age'], T[k]['gender'], T[k]['dnmt3a'], T[k]['tet2'], T[k]['clone_size'], m])
c = collections.Counter(g for _, g, _ in rows)
print(dict(c), '| files', len(rows), '| GB', round(sum(B[k]['size'] for k, _, _ in rows) / 1e9, 1), '| carriers short of 2 controls:', short)
