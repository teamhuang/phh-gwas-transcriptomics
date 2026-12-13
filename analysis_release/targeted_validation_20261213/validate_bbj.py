import csv,json
from pathlib import Path
from validate_bakker import estimate
p=Path(__file__).resolve().parent
exp={r['SNP']:r for r in csv.DictReader(open(p/'fixed_exposure.csv'))}
rows=[]
for r in csv.DictReader(open(p/'bbj_original_matches.csv')):
 e=exp[r['SNP']]
 assert (e['effect_allele.exposure'],e['other_allele.exposure'])==(r['ea_x'],r['oa_x'])
 rows.append(dict(SNP=r['SNP'],bx=float(e['beta.exposure']),by=float(r['beta_y_al']),sy=float(r['se_y'])))
result=estimate(rows)
(p/'bbj_all_available.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result,indent=2))
