import os
from pathlib import Path
base=Path(os.getenv("DATA_DIR","../../results/01_data"))
with (base/'eQTLGen_full_eqtl_summary.tsv').open('rb') as f, open('inputs/region.tsv','wb') as g:
 g.write(next(f))
 for line in f:
  if b'\t16\t' in line:
   v=line.split(b'\t')
   if v[7]==b'16' and abs(int(v[8])-75516282)<=1000000 and v[1]==b'16' and abs(int(v[2])-75516282)<=1000000 and abs(int(v[2])-int(v[8]))<=1000000:g.write(line)

