"""Resume public ENA ranges; final complete-file ENA MD5 is mandatory.

HTTPS became unreachable during transfer. Official public HTTP endpoint is
used as transport fallback; no biological data enter fitting before MD5.
Run again to resume missing ranges. Existing pieces are never overwritten.
"""
from pathlib import Path
import requests,json,concurrent.futures,time,hashlib,itertools
O=Path(__file__).resolve().parents[1];D=O/'01_candidates';raw=D/'PRJEB62450/fastq';step=16*1024*1024
raw.mkdir(parents=True,exist_ok=True);(raw/'chunks').mkdir(exist_ok=True)
manifest=json.loads((D/'PRJEB62450_download_manifest.json').read_text());jobs=[]
for j in manifest:
 p=raw/j['file'];prefix=raw/(j['file']+'.part');offset=prefix.stat().st_size if prefix.exists() else 0
 if p.exists() and p.stat().st_size==j['bytes']:continue
 for s in range(offset,j['bytes'],step):
  e=min(s+step,j['bytes'])-1;dest=raw/'chunks'/(j['file']+'.'+str(s))
  if not dest.exists() or dest.stat().st_size!=e-s+1:jobs.append((j,s,e,dest))
# Independent verification ranges for already diagnosed checksum failures.
repairs=[j for j in manifest if (raw/(j['file']+'.verified_prefix')).exists() and not (raw/j['file']).exists()]
for j in repairs:
 prefix=raw/(j['file']+'.part');offset=prefix.stat().st_size
 for s in range(offset,j['bytes'],step):
  e=min(s+step,j['bytes'])-1;dest=raw/'rechecked_chunks'/j['run']/str(s);dest.parent.mkdir(parents=True,exist_ok=True)
  if not dest.exists() or dest.stat().st_size!=e-s+1:jobs.append((j,s,e,dest))
def one(q):
 j,s,e,dest=q
 for a in range(8):
  try:
   u=j['url'].replace('https://','http://')
   # Query prevents reuse of an earlier range in a shared HTTP cache.
   if dest.parent.parent.name in ['prefix_repair','rechecked_chunks']:u+=f'?integrity_range={s}'
   with requests.get(u,headers={'Range':f'bytes={s}-{e}'},stream=True,timeout=(15,50)) as r:
    r.raise_for_status();assert r.status_code==206 and r.headers.get('Content-Range','').startswith(f'bytes {s}-{e}/')
    tmp=dest.with_suffix(dest.suffix+'.resume')
    with tmp.open('wb') as f:
     for b in r.iter_content(256*1024):f.write(b)
   assert tmp.stat().st_size==e-s+1
   assert b'<Error><Code>' not in tmp.read_bytes(),'Gateway XML error inside ranged binary response'
   tmp.replace(dest);return {'run':j['run'],'start':s,'status':'complete'}
  except Exception as ex:
   if a==7:return {'run':j['run'],'start':s,'status':'failed','error':str(ex)}
   time.sleep(min(2*(a+1),12))
# Interleave files to avoid serializing all remaining work behind one run.
groups={}
for q in jobs:groups.setdefault(q[0]['run'],[]).append(q)
jobs=[q for row in itertools.zip_longest(*groups.values()) for q in row if q is not None]
began=time.time();results=[]
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
 fs=[ex.submit(one,q) for q in jobs]
 for f in concurrent.futures.as_completed(fs):
  results.append(f.result())
  if len(results)%10==0 or len(results)==len(jobs):print(json.dumps({'done':len(results),'jobs':len(jobs),'failed':sum(r['status']=='failed' for r in results),'seconds':round(time.time()-began)}),flush=True)
(D/'PRJEB62450_resume_results.json').write_text(json.dumps(results,indent=2))
for j in repairs:
 offset=(raw/(j['file']+'.verified_prefix')).stat().st_size;starts=list(range(offset,j['bytes'],step));blocks=[raw/'rechecked_chunks'/j['run']/str(s) for s in starts]
 if all(p.exists() and p.stat().st_size==min(step,j['bytes']-s) for p,s in zip(blocks,starts)):
  (raw/(j['file']+'.rechecked_complete')).write_text('All nonprefix ranges independently reacquired')
print('Resume complete; independent watcher performs complete-file MD5 before quantification.',flush=True)
