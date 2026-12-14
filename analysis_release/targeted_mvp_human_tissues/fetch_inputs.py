from pathlib import Path
import subprocess,hashlib,time,sys,re
pub=Path(__file__).resolve().parent
raw=pub.parent/'inputs'
raw.mkdir(exist_ok=True)
previous='https://raw.githubusercontent.com/teamhuang/phh-gwas-transcriptomics/d98436e4c98d18b0f0f711fa14d0ea12e9ce0fcb/analysis_release/'
def fetch(url,file):
 if file.exists():return
 subprocess.run(['curl','-4','-fsSL','--retry','6','--retry-delay','6',url,'-o',str(file)],check=True)
for folder,file in [('targeted_validation_20261213','bbj_original_matches.csv'),('targeted_ukb_sah_20261214','ukb_sah_results.csv'),('selection_and_coloc_audit','selection.csv'),('selection_and_coloc_audit','screen.csv')]:
 fetch(previous+folder+'/'+file,raw/file)
for name in ['GSE282557']+['GSM'+str(9431042+i) for i in range(1,9)]:
 f=raw/name
 fetch('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+name+'&targ=self&form=text&view=brief',f)
 for line in f.read_text().splitlines():
  if 'supplementary_file' not in line:continue
  u=line.split(' = ')[-1].replace('ftp://','https://')
  if 'FITHiChIP' in u and u.endswith('.bed.gz'):fetch(u,raw/('SMC.bed.gz' if '_SMC_' in u else 'EC.bed.gz'))
  if name.startswith('GSM'):
   i=int(name[3:])-9431042
   if u.endswith('features.tsv.gz'):fetch(u,raw/f'cp{i}.genes.gz')
   if u.endswith('matrix.mtx.gz'):fetch(u,raw/f'cp{i}.mtx.gz')
import concurrent.futures as cf
import json,re,gzip
def retrieve(item):
 k,u=item;file=raw/k
 if file.exists() and file.stat().st_size>0:return
 for j in range(5):
  a=subprocess.run(['curl','-4','-fsSL','--connect-timeout','10','--max-time','60',u],capture_output=True)
  if not a.returncode and len(a.stdout)>5:
   file.write_bytes(a.stdout);break
  time.sleep(j+2)
 if not file.exists():print('missing',k)
def batch(d):
 with cf.ThreadPoolExecutor(5) as pool:list(pool.map(retrieve,d.items()))
vs='rs1017239 rs144287946 rs66685023 rs7206731 rs11149831 rs2738814 rs4820308 rs111501686 rs1129448 rs186669991 rs75464485'.split()
genes=['CFDP1','ENSG00000261783','BCAR1','GCAT','TRIOBP']
gt='https://gtexportal.org/api/v2/'
tissues=['Artery_Aorta','Artery_Coronary','Artery_Tibial']
urls={g:gt+'reference/gene?geneId='+g+'&gencodeVersion=v26&genomeBuild=GRCh38%2Fhg38' for g in genes}
urls.update({s:'https://rest.ensembl.org/variation/human/'+s+'?content-type=application/json' for s in vs})

batch(urls)
urls={}
for g in genes:
 gid=json.loads((raw/g).read_bytes())['data'][0]['gencodeId']
 for t in tissues:urls[g+'_'+t]=gt+'association/singleTissueEqtl?gencodeId='+gid+'&tissueSiteDetailId='+t+'&datasetId=gtex_v8&itemsPerPage=1000'
for v in vs:
 m=json.loads((raw/v).read_bytes())['mappings'][0];p=m['start'];c=m['seq_region_name']
 urls['ccre_'+v]=f'https://api.genome.ucsc.edu/getData/track?genome=hg38;track=encodeCcreCombined;chrom=chr{c};start={p-1};end={p}'
batch(urls)
for g in genes:
 for t in tissues:
  f=raw/(g+'_'+t)
  if not f.exists():continue
  a=json.loads(f.read_bytes());print(g,t,a['paging_info']['totalNumberOfItems'],[x['snpId'] for x in a['data'] if x['snpId'] in vs])
