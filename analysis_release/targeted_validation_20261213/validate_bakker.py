"""Targeted post hoc CFDP1 test. No outcome-based instrument selection."""
import csv,gzip,math,json,hashlib,argparse
from pathlib import Path
def estimate(rows):
 weights=[r['bx']**2/r['sy']**2 for r in rows]
 b=sum(r['bx']*r['by']/r['sy']**2 for r in rows)/sum(weights)
 q=sum((r['by']-b*r['bx'])**2/r['sy']**2 for r in rows)
 fe=1/math.sqrt(sum(weights));se=fe*math.sqrt(max(1,q/(len(rows)-1))) if len(rows)>1 else fe
 return dict(n=len(rows),beta=b,se=se,OR=math.exp(b),lower=math.exp(b-1.96*se),upper=math.exp(b+1.96*se),P=math.erfc(abs(b/se)/math.sqrt(2)),Q=q,FE_SE=fe,weights={r['SNP']:w/sum(weights) for r,w in zip(rows,weights)})
def main():
 a=argparse.ArgumentParser();a.add_argument('--gwas',required=True);a.add_argument('--exposure',required=True);a.add_argument('--out',required=True);args=a.parse_args()
 g=Path(args.gwas);digest=hashlib.md5(g.read_bytes()).hexdigest()
 assert digest in ['d8b7a75f6bdd3af082f10764a70823c6','e3543e0465f573909aecff995fa44d95'],'Wrong source or corrupt file'
 exp={r['SNP']:r for r in csv.DictReader(open(args.exposure,encoding='utf-8-sig'))}
 fixed=['rs1017239','rs144287946','rs66685023','rs7206731'];assert set(exp)==set(fixed)
 found={}
 with gzip.open(g,'rt') as f:
  for r in csv.DictReader(f,delimiter='\t'):
   if r['SNP'] in exp:
    assert r['SNP'] not in found,'Duplicate rsID'
    found[r['SNP']]=r
 rows=[];coverage=[]
 comp=lambda x:x.translate(str.maketrans('ACGT','TGCA'))
 for snp in fixed:
  e=exp[snp];r=found.get(snp)
  if r is None:coverage.append({'SNP':snp,'status':'missing'});continue
  ea=e['effect_allele.exposure'];oa=e['other_allele.exposure'];pair=(r['A_EFF'],r['A_NONEFF'])
  if set(pair) in [set('AT'),set('CG')]:coverage.append({'SNP':snp,'status':'palindromic'});continue
  if pair in [(ea,oa),(comp(ea),comp(oa))]:sign=1
  elif pair in [(oa,ea),(comp(oa),comp(ea))]:sign=-1
  else:coverage.append({'SNP':snp,'status':'allele_mismatch'});continue
  bx=float(e['beta.exposure']);by=sign*float(r['BETA']);sy=float(r['SE'])
  assert all(math.isfinite(v) for v in [bx,by,sy]) and bx!=0 and sy>0
  rows.append(dict(SNP=snp,bx=bx,by=by,sy=sy));coverage.append(dict(SNP=snp,status='aligned',alignment=sign))
 result=estimate(rows) if rows else {'n':0,'status':'not_estimable_no_fixed_instruments_available'};result['source_md5']=digest;result['coverage']=coverage
 result['leave_one_out']={r['SNP']:estimate([x for x in rows if x['SNP']!=r['SNP']]) for r in rows} if len(rows)>1 else {}
 out=Path(args.out);out.mkdir(parents=True,exist_ok=True)
 (out/'aggregate_results.json').write_text(json.dumps(result,indent=2))
 # Per-variant source statistics are deliberately not redistributed.
 print(json.dumps(result,indent=2))
if __name__=='__main__':main()

