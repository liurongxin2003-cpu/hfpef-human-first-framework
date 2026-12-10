"""Undo the deposited log1p(10000*counts/library) transform using obs/ncount.
This is a scale repair, not a new CellBender fit or a repeated QC/annotation.
"""
from pathlib import Path
import h5py,numpy as np,pandas as pd,json
from scipy import sparse
O=Path(__file__).resolve().parents[1];R=O.parents[1]/'06_研究资料';D=O/'03_sex/reconstructed_corrected_counts'
meta=pd.read_csv(R/'metadata/HFpEF_pseudobulk_sample_manifest_v1.tsv',sep='\t',dtype={'donor_id':str});meta=meta[meta.included].reset_index(drop=True);keys={(r.original_cell_type,r.donor_id):i for i,r in enumerate(meta.itertuples())}
D.mkdir(parents=True,exist_ok=True)
rows=[];max_error=0.;equal_X=True
with h5py.File(R/'data/processed/SCP3342/HFpEF_snRNAseq_single_cell_portal_10.14.2025.h5ad','r') as h:
 def cat(k):
  g=h['obs/'+k];return g['categories'][:].astype('U')[g['codes'][:]]
 donor=cat('donor_id');cell=cat('original_cell_type');genes=h['var/_index'][:].astype('U');lib=h['obs/ncount'][:];ng=h['obs/ngenes'][:];g=h['layers/raw_count_cellbender'];ip=g['indptr'][:];sums=np.zeros((len(meta),len(genes)),dtype=np.int64)
 for st in range(0,len(donor),256):
  en=min(st+256,len(donor));a,b=map(int,[ip[st],ip[en]]);v=g['data'][a:b];ind=g['indices'][a:b];ptr=ip[st:en+1]-a
  repeated_lib=np.repeat(lib[st:en],np.diff(ptr));back=np.expm1(v.astype(float))*repeated_lib/10000;rounded=np.rint(back).astype(np.int64);err=np.abs(back-rounded);max_error=max(max_error,float(err.max(initial=0)))
  assert np.isfinite(back).all() and max_error<.01 and (rounded>0).all()
  x=sparse.csr_matrix((rounded,ind,ptr),shape=(en-st,len(genes)));tot=np.asarray(x.sum(1)).ravel();nn=np.diff(ptr)
  assert np.array_equal(tot,np.rint(lib[st:en]).astype(np.int64));assert np.array_equal(nn,ng[st:en])
  gx=h['X'];assert np.array_equal(ip[st:en+1],gx['indptr'][st:en+1]);equal_X=equal_X and np.array_equal(v,gx['data'][a:b]) and np.array_equal(ind,gx['indices'][a:b])
  dest=np.array([keys.get((c,d),-1) for c,d in zip(cell[st:en],donor[st:en])]);ok=np.flatnonzero(dest>=0)
  mapping=sparse.csr_matrix((np.ones(len(ok),dtype=np.int64),(dest[ok],ok)),shape=(len(meta),en-st));sums+=(mapping@x).toarray()
  rows.append(dict(start=st,end=en,max_integer_reconstruction_error=float(err.max(initial=0)),all_library_totals_exact=True,all_detected_gene_counts_exact=True))
  if st%8192==0:print('Reconstructed',en,flush=True)
 for ct in meta.original_cell_type.unique():
  ix=np.flatnonzero(meta.original_cell_type.eq(ct));df=pd.DataFrame(sums[ix].T,columns=meta.loc[ix,'donor_id']);df.insert(0,'gene_symbol',genes);df.to_csv(D/f'{ct}_CellBender_pseudobulk.tsv.gz',sep='\t',index=False)
pd.DataFrame(rows).to_csv(D/'matrix_scale_validation.tsv',sep='\t',index=False)
(D/'reconstruction.json').write_text(json.dumps(dict(n_nuclei=len(donor),n_frozen_pseudobulks=len(meta),max_rounding_error=max_error,layer_equals_X=equal_X,all_ncount_row_totals_recovered_exactly=True,all_ngenes_recovered_exactly=True,transform='round(expm1(layer) * obs.ncount / 10000)',interpretation='integer count-equivalent reconstruction of deposited CellBender-derived layer; not a new ambient-removal fit',prior_direct_log_layer_sum='INVALID for count modeling; preserved in inherited output and not used as evidence'),indent=2))
