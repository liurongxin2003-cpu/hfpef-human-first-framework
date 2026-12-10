"""Download complete public mRNA runs, with bounded retries and recorded checksums."""
from pathlib import Path
import requests,pandas as pd,concurrent.futures,time,json,hashlib,sys
O=Path(__file__).resolve().parents[1];D=O/'01_candidates';cohort=sys.argv[1] if len(sys.argv)>1 else 'PRJEB62450'
raw=D/cohort/'fastq';raw.mkdir(parents=True,exist_ok=True)
dt=pd.read_csv(D/(cohort+'_runs.tsv'),sep='\t').fillna('');dt=dt[dt.library_strategy.eq('RNA-Seq')]
# Obtain official MD5s, rather than treating a partial file as complete.
u=f'https://www.ebi.ac.uk/ena/portal/api/filereport?accession={cohort}&result=read_run&fields=run_accession,fastq_ftp,fastq_md5,fastq_bytes&format=tsv'
r=requests.get(u,timeout=30);r.raise_for_status();(D/(cohort+'_checksums.tsv')).write_text(r.text,encoding='utf-8')
md=pd.read_csv(D/(cohort+'_checksums.tsv'),sep='\t').fillna('');jobs=[]
for _,row in dt.iterrows():
 v=md[md.run_accession.eq(row.run_accession)].iloc[0]
 for url,checksum,size in zip(v.fastq_ftp.split(';'),v.fastq_md5.split(';'),str(v.fastq_bytes).split(';')):
  jobs.append(dict(run=row.run_accession,sample=row.sample_title,url='https://'+url,md5=checksum,bytes=int(size),file=Path(url).name))
(D/(cohort+'_download_manifest.json')).write_text(json.dumps(jobs,indent=2))
def digest(p):
 h=hashlib.md5()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
def one(j):
 p=raw/j['file'];part=p.with_suffix(p.suffix+'.part');start=time.time()
 if p.exists() and p.stat().st_size==j['bytes'] and digest(p)==j['md5']:return dict(**j,status='verified_existing')
 for attempt in range(1,5):
  try:
   offset=part.stat().st_size if part.exists() else 0
   with requests.get(j['url'],headers={'Range':f'bytes={offset}-'} if offset else {},stream=True,timeout=(15,45)) as rr:
    rr.raise_for_status()
    if offset and rr.status_code!=206:offset=0
    with part.open('ab' if offset else 'wb') as f:
     for b in rr.iter_content(256*1024):f.write(b)
   if part.stat().st_size!=j['bytes']:raise ValueError('Incomplete byte count')
   check=digest(part)
   if check!=j['md5']:raise ValueError('MD5 mismatch')
   part.replace(p);res=dict(**j,status='verified_complete',seconds=round(time.time()-start,2),attempts=attempt)
   print(json.dumps(res),flush=True);return res
  except Exception as e:
   print(json.dumps(dict(run=j['run'],attempt=attempt,error=str(e),partial_bytes=part.stat().st_size if part.exists() else 0)),flush=True)
   if attempt==4:return dict(**j,status='FAILED',error=str(e))
with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex:results=list(ex.map(one,jobs))
(D/(cohort+'_download_results.json')).write_text(json.dumps(results,indent=2));print('COMPLETE',cohort,len(results),flush=True)
