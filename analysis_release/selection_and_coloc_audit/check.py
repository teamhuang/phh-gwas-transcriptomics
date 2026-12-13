from pathlib import Path
import csv, collections, math
base=Path(__file__).resolve().parent
def load(name):
    with (base/name).open(encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))
mapping={'I9_SAH':'sah','I9_ICH':'ich','G6_HYDROCEPH':'hydrocephalus','G6_HCCOMM':'communicating_hc','G6_HCOBSTR':'obstructive_hc'}
sel={r['gene']:r for r in load('selection.csv')}
tests=[r for r in load('screen.csv') if r['raw_fdr']]
assert len(sel)==163 and len(tests)==810
counts=collections.Counter()
hits=collections.Counter()
for r in tests:
    x=sel[r['gene']]['reverse_endpoint']
    group='other selection' if not x else ('same reverse endpoint' if mapping[x]==r['outcome_set'] else 'different reverse endpoint')
    counts[group]+=1
    if float(r['raw_fdr'])<0.05:
        hits[group]+=1
        print(group,r['gene'],r['outcome_set'])
    p=math.erfc(abs(float(r['raw_b'])/float(r['raw_se']))/math.sqrt(2))
    assert abs(p-float(r['raw_pval']))<1e-6
print('Primary tests',dict(counts),'Within-panel discoveries',dict(hits))
print('Reverse-screened genes with reverse q < 0.05',sum(float(r['reverse_q'])<0.05 for r in sel.values() if r['reverse_q']))
for r in load('regional.csv'):
    print(r['gene'],r['endpoint'],r['primary_variants'],r['blood_PP4'],r['HEIDI_P'])
