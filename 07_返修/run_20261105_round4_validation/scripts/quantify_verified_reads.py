"""Assemble any fully downloaded run and quantify it while remaining downloads proceed."""
from pathlib import Path
import json,hashlib,time,subprocess,concurrent.futures,sys
from quant_utils import read_run_info
O=Path(__file__).resolve().parents[1];D=O/'01_candidates';cohort='PRJEB62450';raw=D/cohort/'fastq';chunks=raw/'chunks';CHUNK=16*1024*1024
manifest=json.loads((D/(cohort+'_download_manifest.json')).read_text());exe=D/'tools/kallisto/kallisto/kallisto.exe';idx=D/'reference/GRCh38_Ensembl99.idx'
assert idx.exists()
def md5(p):
 h=hashlib.md5()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
def assemble(j):
 p=raw/j['file'];part=p.with_suffix(p.suffix+'.part');verified=raw/(j['file']+'.verified_prefix');part=verified if verified.exists() else part;offset=part.stat().st_size if part.exists() else 0
 if p.exists() and p.stat().st_size==j['bytes']:assert md5(p)==j['md5'];return p
 rechecked=(raw/(j['file']+'.rechecked_complete')).exists()
 pieces=([part] if offset else [])+[(raw/'rechecked_chunks'/j['run']/str(s) if rechecked else chunks/(j['file']+'.'+str(s))) for s in range(offset,j['bytes'],CHUNK)]
 if not all(p0.exists() and p0.stat().st_size>0 for p0 in pieces):return None
 for s,p0 in zip(range(offset,j['bytes'],CHUNK),pieces[1:] if offset else pieces):
  if p0.stat().st_size!=min(CHUNK,j['bytes']-s):return None
 dest=p.with_suffix(p.suffix+'.ready')
 with dest.open('wb') as out:
  for piece in pieces:
   with piece.open('rb') as f:
    for b in iter(lambda:f.read(8*1024*1024),b''):out.write(b)
 assert dest.stat().st_size==j['bytes'] and md5(dest)==j['md5'],j['run'];dest.replace(p)
 print('VERIFIED',j['run'],flush=True);return p
def quant(j,p):
 out=O/'02_validation/kallisto'/j['run'];out.mkdir(parents=True,exist_ok=True)
 cmd=[str(exe),'quant','-i',str(idx),'-o',str(out),'--single','-l','200','-s','20','-t','4','--plaintext',str(p)]
 with (O/'logs'/('quant_'+j['run']+'.log')).open('w') as f:r=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT)
 r.check_returncode();info=read_run_info(out/'run_info.json');print('QUANTIFIED',j['run'],info.get('n_processed'),info.get('p_pseudoaligned'),flush=True)
 (out/'command.json').write_text(json.dumps(cmd,indent=2));return j['run']
submitted=set();pending=[];began=time.time();bad={}
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
 while len(submitted)<len(manifest):
  for j in manifest:
   if j['run'] in submitted:continue
   old=O/'02_validation/kallisto'/j['run']/'run_info.json'
   if old.exists() and (old.parent/'abundance.tsv').exists():submitted.add(j['run']);continue
   signature=((raw/(j['file']+'.verified_prefix')).exists(),(raw/(j['file']+'.rechecked_complete')).exists())
   if j['run'] in bad and bad[j['run']]==signature:continue
   try:p=assemble(j)
   except AssertionError:
    bad[j['run']]=signature
    with (O/'logs/download_integrity_pending.log').open('a') as f:f.write(j['run']+' failed assembled MD5; excluded until repaired\n')
    print('MD5 REPAIR NEEDED',j['run'],flush=True);continue
   if p is not None:pending.append(pool.submit(quant,j,p));submitted.add(j['run'])
  if time.time()-began>10800:raise TimeoutError('Full-input quantification still incomplete after 3 hours')
  if len(submitted)<len(manifest):time.sleep(10)
 for f in concurrent.futures.as_completed(pending):f.result()
print('ALL QUANTIFIED',len(manifest),flush=True)
