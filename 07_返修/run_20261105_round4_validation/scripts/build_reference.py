from pathlib import Path
import requests,gzip,csv,re,subprocess,json,hashlib
O=Path(__file__).resolve().parents[1];D=O/'01_candidates';ref=D/'reference';ref.mkdir(exist_ok=True)
p=D/'Homo_sapiens.GRCh38.ncrna.fa.gz';u='https://ftp.ensembl.org/pub/release-99/fasta/homo_sapiens/ncrna/Homo_sapiens.GRCh38.ncrna.fa.gz'
if not p.exists():
 with requests.get(u,timeout=(20,45),stream=True) as rr:
  rr.raise_for_status()
  with p.open('wb') as f:
   for b in rr.iter_content(256*1024):f.write(b)
combined=ref/'GRCh38_Ensembl99_transcripts.fa';rows=[];seen=set()
with combined.open('w',encoding='ascii') as out:
 for inp in [D/'Homo_sapiens.GRCh38.cdna.all.fa.gz',p]:
  with gzip.open(inp,'rt') as f:
   for line in f:
    if line.startswith('>'):
     tx=line.split()[0][1:];assert tx not in seen,tx;seen.add(tx)
     gene=re.search(r' gene:(\S+)',line);sym=re.search(r' gene_symbol:(\S+)',line)
     rows.append([tx,gene[1] if gene else '',sym[1] if sym else '',inp.name]);out.write('>'+tx+'\n')
    else:out.write(line)
with (ref/'transcript_gene_symbol_map.tsv').open('w',encoding='utf-8',newline='') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['transcript_id','ensembl_gene_id','gene_symbol','reference_source']);w.writerows(rows)
exe=D/'tools/kallisto/kallisto/kallisto.exe';cmd=[str(exe),'index','-i',str(ref/'GRCh38_Ensembl99.idx'),str(combined)]
with (O/'logs/kallisto_index.log').open('w') as f:r=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT)
print('index return code',r.returncode,'transcripts',len(rows),flush=True);r.check_returncode()
(ref/'reference_provenance.json').write_text(json.dumps(dict(release=99,genome='GRCh38',transcripts=len(rows),ncRNA_url=u,command=cmd),indent=2))
