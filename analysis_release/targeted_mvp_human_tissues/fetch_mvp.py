from pathlib import Path
import subprocess,concurrent.futures as cf,sys,os,time,hashlib
base=Path(__file__).resolve().parent
raw=base.parent/'inputs'
raw.mkdir(exist_ok=True)
def download(url,target,size,offset=0,workers=6,step=8388608):
 dest=raw/target
 if dest.exists() and dest.stat().st_size==size:return dest
 parts=raw/(target+'.parts');parts.mkdir(exist_ok=True)
 def part(i):
  f=parts/str(i);n=min(step,size-i)
  if f.exists() and f.stat().st_size==n:return
  for j in range(18):
   if j:time.sleep(min(45,5*j))
   x=subprocess.run(['curl','-4','-fsSL','--max-time','180','--max-filesize',str(n),'--range',f'{offset+i}-{offset+i+n-1}',url,'-o',str(f)],capture_output=True)
   if x.returncode==0 and f.stat().st_size==n:return
  raise RuntimeError((i,x.stderr[:180]))
 starts=list(range(0,size,step))
 with cf.ThreadPoolExecutor(workers) as pool:
  for k,_ in enumerate(pool.map(part,starts)):
   if k%15==0:print(target,k+1,len(starts),flush=True)
 with dest.open('wb') as o:
  for i in starts:o.write((parts/str(i)).read_bytes())
 return dest
if __name__=='__main__':
 import gzip
 url='https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs002453/phs002453.v1.p1/analyses/GIA/phs002453.MVP_R4.1000G_AGR.GIA.PheCodes_CirculatorySystem_batch2.analysis-PI.MULTI.tar'
 f=download(url,'mvp.gz',618223960,96901611520,4)
 with gzip.open(f,'rb') as z,(raw/'mvp_hits.tsv').open('wb') as o:
  o.write(next(z))
  ids=set(x.encode() for x in 'rs1017239 rs144287946 rs66685023 rs7206731 rs11149831 rs2738814'.split())
  for l in z:
   if l.split(b'\t',1)[0] in ids:o.write(l)
 print((raw/'mvp_hits.tsv').read_text())
