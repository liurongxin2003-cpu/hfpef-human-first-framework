"""Resume complete public FASTQs with bounded byte ranges and final ENA MD5."""
from pathlib import Path
import requests,json,concurrent.futures,hashlib,threading,time,sys
O=Path(__file__).resolve().parents[1];D=O/'01_candidates';cohort=sys.argv[1] if len(sys.argv)>1 else 'PRJEB62450'
raw=D/cohort/'fastq';chunks=raw/'chunks';chunks.mkdir(exist_ok=True)
manifest=json.loads((D/(cohort+'_download_manifest.json')).read_text());jobs=[];prefix={};CHUNK=16*1024*1024
for j in manifest:
 p=raw/j['file'];part=p.with_suffix(p.suffix+'.part');offset=part.stat().st_size if part.exists() else 0;prefix[j['file']]=offset
 if p.exists() and p.stat().st_size==j['bytes']:continue
 for start in range(offset,j['bytes'],CHUNK):jobs.append(dict(source=j,start=start,end=min(start+CHUNK,j['bytes'])-1))
lock=threading.Lock();done=0;fail=[];began=time.time()
def one(q):
 j=q['source'];s=q['start'];e=q['end'];p=chunks/(j['file']+'.'+str(s));tmp=p.with_suffix(p.suffix+'.part')
 if p.exists() and p.stat().st_size==e-s+1:return True
 for attempt in range(5):
  try:
   with requests.get(j['url'],headers={'Range':f'bytes={s}-{e}'},stream=True,timeout=(20,50)) as r:
    r.raise_for_status();assert r.status_code==206 and r.headers.get('Content-Range','').startswith(f'bytes {s}-{e}/')
    n=0
    with tmp.open('wb') as f:
     for b in r.iter_content(256*1024):f.write(b);n+=len(b)
   assert n==e-s+1,(n,e-s+1);tmp.replace(p);return True
  except Exception as ex:
   if attempt==4:return dict(file=j['file'],start=s,error=str(ex))
with concurrent.futures.ThreadPoolExecutor(max_workers=16) as ex:
 for result in ex.map(one,jobs):
  done+=1
  if result is not True:fail.append(result)
  if done%10==0 or done==len(jobs):
   status=dict(completed_chunks=done,total_chunks=len(jobs),failed_chunks=len(fail),elapsed_seconds=round(time.time()-began),completed_GB=round((sum(prefix.values())+done*CHUNK)/1e9,2))
   (D/(cohort+'_chunk_progress.json')).write_text(json.dumps(status));print(json.dumps(status),flush=True)
if fail:(D/(cohort+'_chunk_failures.json')).write_text(json.dumps(fail,indent=2));raise SystemExit(2)
outputs=[]
for j in manifest:
 p=raw/j['file'];offset=prefix[j['file']];pieces=[]
 if p.exists() and p.stat().st_size==j['bytes']:pieces=[p]
 else:
  if offset:pieces.append(p.with_suffix(p.suffix+'.part'))
  pieces.extend(chunks/(j['file']+'.'+str(s)) for s in range(offset,j['bytes'],CHUNK))
  assembled=p.with_suffix(p.suffix+'.assembling')
  with assembled.open('wb') as out:
   for piece in pieces:
    with piece.open('rb') as f:
     for b in iter(lambda:f.read(8*1024*1024),b''):out.write(b)
  assert assembled.stat().st_size==j['bytes'];h=hashlib.md5()
  with assembled.open('rb') as f:
   for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
  assert h.hexdigest()==j['md5'],j['file'];assembled.replace(p)
 outputs.append(dict(**j,status='verified_complete'))
 print('MD5 VERIFIED',j['file'],flush=True)
(D/(cohort+'_download_results.json')).write_text(json.dumps(outputs,indent=2));print('ALL COMPLETE',cohort,flush=True)
