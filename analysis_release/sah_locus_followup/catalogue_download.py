"""Fetch only selected GTEx v10 gene-expression regions from eQTL Catalogue release 8."""
import io,struct,requests,time,concurrent.futures as cf
import pyarrow.parquet as pq,pyarrow as pa,pandas as pd
from pathlib import Path
inputs=Path('inputs')
def part(url,key):
 for i in range(6):
  try:
   r=requests.get(url,headers={'Range':'bytes='+key},timeout=80)
   assert r.status_code==206 and (key.startswith('-') or key+'/' in r.headers['Content-Range'])
   return r.content,int(r.headers['Content-Range'].split('/')[-1])
  except Exception:
   if i==5:raise
   time.sleep(2+i)
def meta(q):
 u='https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/susie/QTS000015/'+q+'/'+q+'.lbf_variable.parquet'
 f=inputs/(q+'.lbf.footer')
 if not f.exists():
  x,n=part(u,'-8')
  length=struct.unpack('<I',x[:4])[0]+8
  f.write_bytes(part(u,str(n-length)+'-'+str(n-1))[0])
 m=pq.ParquetFile(io.BytesIO(b'PAR1'+f.read_bytes())).metadata
 return u,m

targets={'ENSG00000153774':'CFDP1','ENSG00000050820':'BCAR1','ENSG00000261783':'RP11-252K23.2'}
def download(q):
 u,m=meta(q)
 path=inputs/(q+'.credible_sets.parquet')
 if not path.exists():
  for i in range(4):
   try:
    res=requests.get(u.replace('.lbf_variable.','.credible_sets.'),timeout=100)
    res.raise_for_status()
    assert res.content.endswith(b'PAR1')
    path.write_bytes(res.content);break
   except Exception:
    if i==3:raise
    time.sleep(4)
 ct=pd.read_parquet(path)
 ct[ct.molecular_trait_id.isin(targets)].to_csv(inputs/(q+'.cs.csv'),index=False)
 groups=[]
 for i in range(m.num_row_groups):
  r=m.row_group(i)
  a,b=r.column(3).statistics,r.column(4).statistics
  if a.min<='16'<=a.max and b.min<=75982384 and b.max>=74982384:groups.append(i)
 print(q,groups,flush=True)
 class Buffer(io.RawIOBase):
  def readable(self):return True
  def seekable(self):return True
  def seek(self,pos,whence=0):
   self.pos=pos+[0,self.pos,self.size][whence];return self.pos
  def tell(self):return self.pos
  def read(self,n=-1):
   off=self.pos-self.start
   assert off>=0 and off+n<=len(self.data)
   self.pos+=n;return self.data[off:off+n]
 def read(i):
  r=m.row_group(i)
  x=Buffer();x.pos=0
  x.start=min(r.column(0).dictionary_page_offset or 10**15,r.column(0).data_page_offset)
  end=max(min(c.dictionary_page_offset or 10**15,c.data_page_offset)+c.total_compressed_size for c in (r.column(j) for j in range(r.num_columns)))
  file=inputs/(q+'_lbf_'+str(i)+'.bin')
  if not file.exists():file.write_bytes(part(u,str(x.start)+'-'+str(end-1))[0])
  x.data=file.read_bytes();x.size=end
  t=pq.ParquetFile(x,metadata=m).read_row_group(i,use_threads=False).to_pandas()
  return t[(t.chromosome=='16')&t.molecular_trait_id.isin(targets)]
 with cf.ThreadPoolExecutor(3) as pool:
  t=pd.concat(pool.map(read,groups));t['gene_symbol']=t.molecular_trait_id.map(targets)
  print(q,t.gene_symbol.value_counts(),flush=True)
  t.to_csv(inputs/(q+'.lbf.csv'),index=False)
if __name__=='__main__':
 with cf.ThreadPoolExecutor(3) as pool:list(pool.map(download,['QTD000131','QTD000136','QTD000141','QTD000171']))
