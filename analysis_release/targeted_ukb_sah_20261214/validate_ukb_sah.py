import csv,json,math,sys
from pathlib import Path

def estimate(rows):
    weights=[float(r['exposure_beta'])**2/float(r['se'])**2 for r in rows]
    ratios=[float(r['aligned_beta'])/float(r['exposure_beta']) for r in rows]
    beta=sum(w*b for w,b in zip(weights,ratios))/sum(weights)
    q=sum(w*(b-beta)**2 for w,b in zip(weights,ratios))
    se=math.sqrt(max(1,q/(len(rows)-1))/sum(weights))
    return dict(n=len(rows),beta=beta,se=se,lower=beta-1.96*se,upper=beta+1.96*se,P=math.erfc(abs(beta/se)/math.sqrt(2)),Q=q,weights={r['SNP']:w/sum(weights) for r,w in zip(rows,weights)})
if __name__=='__main__':
    base=Path(__file__).parent
    with (base/'ukb_sah_results.csv').open() as f: rows=list(csv.DictReader(f))
    assert len(rows)==4 and len({r['SNP'] for r in rows})==4
    for r in rows:
        assert r['n_complete_samples']=='361194'
        assert set(r['variant'].split(':')[2:])=={r['EA'],r['OA']}
        expected=float(r['beta'])*(1 if r['variant'].split(':')[3]==r['EA'] else -1)
        assert abs(expected-float(r['aligned_beta']))<1e-15
    eligible=[r for r in rows if r['low_confidence_variant']=='false']
    assert len(eligible)==3
    result=estimate(eligible)
    result['scale']='linear probability coefficient per unit genetically predicted expression'
    result['leave_one_out']={r['SNP']:estimate([s for s in eligible if s['SNP']!=r['SNP']]) for r in eligible}
    (base/'ukb_sah_estimate.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
