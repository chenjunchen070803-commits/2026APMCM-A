"""Train-only byte encoding distribution; no physical radiometric claim."""
import torch
import numpy as np,pandas as pd,tifffile,json
from run_q2 import ROOT,SPLIT,DATA,load,apply_selected,fit_affine,sha
def main():
 channels=['optical_storage1','optical_storage2','optical_storage3','sar_storage'];hist=np.zeros((4,256),np.int64)
 for row in SPLIT[SPLIT.split=='train'].itertuples():
  o=tifffile.imread(DATA/row.optical_path);s=tifffile.imread(DATA/row.sar_path);v=~(np.all(o==0,2)&(s==255));x=np.dstack([o[:,:,:3],s])
  for j in range(4):hist[j]+=np.bincount(x[:,:,j][v],minlength=256)
 rows=[];quantiles=[];probabilities=[0,.001,.005,.01,.02,.05,.1,.25,.5,.75,.9,.95,.98,.99,.995,.999,1]
 for j,ch in enumerate(channels):
  cdf=np.cumsum(hist[j])/hist[j].sum()
  for value in range(256):rows.append(dict(channel=ch,value_uint8=value,count=int(hist[j,value]),cdf=cdf[value]))
  for p in probabilities:quantiles.append(dict(channel=ch,probability=p,value_uint8=int(min(255,np.searchsorted(cdf,p,side='left')))))
 pd.DataFrame(rows).to_csv(ROOT/'data/training_input_cdf.csv',index=False);pd.DataFrame(quantiles).to_csv(ROOT/'data/training_input_quantiles.csv',index=False)
 C=load('calibration');roles=pd.read_csv(ROOT/'data/calibration_roles.csv');fit=roles.role.to_numpy()=='fusion_fit';frozen=json.loads((ROOT/'results/FROZEN_SELECTION.json').read_text(encoding='utf-8'));q,h,r,s,p,e=apply_selected(C,frozen);pooled=fit_affine(h[fit],r[fit],s[fit],C['region'][fit],False)
 transfer=dict(frozen_selection_sha256=sha(ROOT/'results/FROZEN_SELECTION.json'),pooled_area_fallback=pooled,fit_ids=C['ids'][fit].tolist(),formula='Ahat=clip(a*A_map_hard+b*S,0,S)',scope='Pooled calibration-fit candidate from attachment only; not validated for Hengzhou. Regional east/west correction must not be transferred by inventing a region identity.',input_semantics='Three optical storage channels followed by separately encoded SAR; fourth optical storage sample excluded. SAR display intensity is not sigma0/dB.',cdf_source='551 train tiles only; conditional valid mask; full pixel byte histograms, no test/target information.')
 (ROOT/'data/TRANSFER_INTERFACE.json').write_text(json.dumps(transfer,indent=2,ensure_ascii=False),encoding='utf-8');print(transfer)
if __name__=='__main__':main()
