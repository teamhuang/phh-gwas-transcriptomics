from pathlib import Path
import requests,struct,gzip,concurrent.futures as cf,time,io,zlib
root='https://storage.googleapis.com/finngen-public-data-r12/'
folder=Path('inputs')
def fetch(k,url,rg=None):
 f=folder/k
 if f.exists():return f.read_bytes()
 for i in range(5):
  try:
   r=requests.get(url,headers={'Range':'bytes='+rg} if rg else {},timeout=100)
   r.raise_for_status()
   if rg:assert r.headers.get('Content-Range','').startswith('bytes '+rg+'/')
   f.write_bytes(r.content);return r.content
  except Exception:
   if i==4:raise
   time.sleep(2+i)
for method,files in [('SUSIE',['snp','cred','cred_99']),('FINEMAP',['snp','region'])]:
 for kind in files:fetch(method+'.'+kind+'.gz',root+'finemap/full/'+method.lower()+'/finngen_R12_I9_SAH.'+method+'.'+kind+'.bgz')
url=root+'ld_matrix/finngen_r12_chr16_ld.tsv.gz'
b=io.BytesIO(gzip.decompress(fetch('ld.tbi',url+'.tbi')))
assert b.read(4)==b'TBI\x01'
def u():return struct.unpack('<I',b.read(4))[0]
assert u()==1
b.read(24);b.read(u())
for _ in range(u()):b.read(4);b.read(16*u())
n=u();idx=[a>>16 for a in struct.unpack('<'+'Q'*n,b.read(8*n))]
start=idx[74482384>>14];stop=idx[(76482384>>14)+2]
print(start,stop,stop-start,flush=True)
def chunk(i):
 key=str(i)+'-'+str(min(i+4194304,stop)-1)
 return fetch('ld.'+str(i),url,key)
with cf.ThreadPoolExecutor(5) as t,open(folder/'ldregion.gz','wb') as f:
 for x in t.map(chunk,range(start,stop,4194304)):f.write(x)
with gzip.open(folder/'ldregion.gz','rt') as f:print(f.readline().strip())
