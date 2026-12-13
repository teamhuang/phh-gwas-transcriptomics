"""Extract the four fixed CFDP1 instruments by GRCh37 coordinate from the Neale Lab round 2 BGZF file."""
import csv, gzip, io, math, struct, subprocess, sys, time
from pathlib import Path
URL='https://broad-ukb-sumstats-us-east-1.s3.amazonaws.com/round2/additive-tsvs/I60.gwas.imputed_v3.both_sexes.tsv.bgz'
SIZE=589397897
MAGIC=bytes.fromhex('1f8b08040000000000ff060042430200')
def get(start,end):
    for attempt in range(4):
        run=subprocess.run(['curl','-fsSL','--max-time','35','--range',f'{start}-{end}',URL],capture_output=True)
        if run.returncode==0 and len(run.stdout)==end-start+1: return run.stdout
    raise RuntimeError(f'Range request failed at {start}-{end}')
def lines(start,length):
    data=get(start,min(start+length-1,SIZE-1)); offset=data.index(MAGIC); parts=[]
    while data[offset:offset+16]==MAGIC and offset+18<len(data):
        size=struct.unpack_from('<H',data,offset+16)[0]+1
        if offset+size>len(data): break
        parts.append(gzip.decompress(data[offset:offset+size]));offset+=size
    return b''.join(parts).decode().splitlines()[1:-1]
def key(line):
    chrom,pos,*_=line.split('\t')[0].split(':')
    return (int(chrom) if chrom.isdigit() else 23,int(pos))
def extract():
    first=(16,75358000);last=(16,75979000)
    lo=0;hi=SIZE-180000
    while hi-lo>190000:
        mid=(hi+lo)//2; start_key=key(lines(mid,130000)[0])
        if start_key < first: lo=mid
        else: hi=mid
    offset=max(0,lo-150000); rows={}
    while offset<SIZE:
        part=lines(offset,560000)
        for line in part:
            if first<=key(line)<=last: rows[line.split('\t')[0]]=line
        if key(part[-1])>last:break
        offset+=460000
    headers=gzip.GzipFile(fileobj=io.BytesIO(get(0,65535))).readline().decode().strip().split('\t')
    return headers,rows
if __name__=='__main__':
    inputs=Path(sys.argv[1]);output=Path(sys.argv[2])
    hdr,records=extract()
    with inputs.open(encoding='utf-8-sig') as f: ivs=list(csv.DictReader(f))
    out=[]
    for iv in ivs:
        matches=[v for k,v in records.items() if k.split(':')[:2]==['16',iv['pos37']] and set(k.split(':')[2:])=={iv['EA'],iv['OA']}]
        if len(matches)!=1: out.append(dict(iv,status='missing or ambiguous'));continue
        row=dict(zip(hdr,matches[0].split('\t')));alt=row['variant'].split(':')[3]
        aligned=float(row['beta'])*(1 if alt==iv['EA'] else -1)
        out.append(dict(iv,**row,aligned_beta=aligned,status='excluded: low confidence' if row['low_confidence_variant']=='true' else 'eligible'))
    with output.open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for r in out for k in r)));w.writeheader();w.writerows(out)
    print(out)

