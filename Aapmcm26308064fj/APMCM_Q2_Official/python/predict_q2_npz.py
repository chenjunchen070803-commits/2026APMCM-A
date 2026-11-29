"""Experimental domain-transfer inference, frozen Q2, explicit external encoding.
Input: inputs uint8[N,256,256,4], valid bool[N,256,256], optional ids.
Never rescales uint16, fits a model, changes a threshold, or applies regional calibration.
"""
import argparse,json,time
from pathlib import Path
import torch
import numpy as np,joblib
from q2_models import UNet,make_features
from run_q2 import ROOT,RF_FILE,NET_FILES,sha
def main():
 p=argparse.ArgumentParser();p.add_argument('--input',required=True);p.add_argument('--output',required=True);p.add_argument('--encoding-json',required=True);a=p.parse_args()
 path=Path(a.output);assert not path.exists(),'Existing predictions protected'
 manifest=json.loads(Path(a.encoding_json).read_text(encoding='utf-8-sig'))
 for k in ['optical_transform','sar_transform','source_dates','source_sensors','local_validation_status']:assert manifest.get(k),f'Missing encoding evidence: {k}'
 assert manifest.get('encoding_adapter_applied') is True,'Explicit encoding adapter required'
 assert manifest.get('common_grid_verified') is True or manifest.get('spatial_alignment_verified') is True,'Inputs must use one checked common coordinate grid'
 # A common grid is not independent GCP validation of absolute coregistration.
 absolute_status=manifest.get('absolute_coregistration_status','Not supplied; absolute coregistration remains unvalidated')
 D=np.load(a.input,allow_pickle=False);x=D['inputs'];v=D['valid'];assert x.dtype==np.uint8 and x.ndim==4 and x.shape[1:]==(256,256,4),'Raw uint16 / arbitrary division by255 is prohibited; supply explicitly encoded uint8 patches.'
 assert v.dtype==bool and v.shape==x.shape[:3]
 ids=D['ids'] if 'ids' in D else np.arange(len(x));frozen=json.loads((ROOT/'results/FROZEN_SELECTION.json').read_text(encoding='utf-8'));config=frozen['map'];assert config['branch'] in ['ordinary','area']
 assert sha(RF_FILE)==frozen['model_sha256']['rf'];rf=joblib.load(RF_FILE);rf.n_jobs=3
 source=NET_FILES[0 if config['branch']=='ordinary' else 1];assert sha(source)==frozen['model_sha256'][config['branch']]
 checkpoint=torch.load(source,map_location='cpu',weights_only=True);net=UNet().to(memory_format=torch.channels_last);net.load_state_dict(checkpoint['state_dict']);net.eval();torch.set_num_threads(4);mu=np.asarray(checkpoint['mean'],np.float32);sd=np.asarray(checkpoint['std'],np.float32)
 R=[];N=[];start=time.monotonic()
 with torch.inference_mode():
  for i,tile in enumerate(x):
   # Feature function uses only optical storage1..3 plus the separately supplied SAR.
   o=np.dstack([tile[:,:,:3],np.zeros((256,256),np.uint8)]);features=make_features(o,tile[:,:,3],'cooc').reshape(-1,22)
   R.append(rf.predict_proba(features)[:,list(rf.classes_).index(True)].reshape(256,256).astype('float32'))
   z=((tile.astype('float32')/255-mu)/sd).transpose(2,0,1)[None];N.append(net(torch.from_numpy(z.copy()).contiguous(memory_format=torch.channels_last)).sigmoid()[0,0].numpy())
   if (i+1)%20==0:print('Frozen Q2 patches',i+1,len(x),flush=True)
 R=np.stack(R);N=np.stack(N);Q=R+config['alpha']*(N-R)
 np.savez_compressed(path,ids=ids,valid=v,p_rf=R,p_nn=N,p_fused=Q,hard_rf=(R>.5)&v,hard_nn=(N>.5)&v,hard_fused=(Q>config['threshold'])&v,branch_disagreement=abs(R-N))
 record=dict(input_file=str(Path(a.input).resolve()),input_sha256=sha(a.input),encoding=manifest,encoding_sha256=sha(a.encoding_json),frozen_selection_sha256=sha(ROOT/'results/FROZEN_SELECTION.json'),model_sha256=frozen['model_sha256'],fusion=config,network_mean=mu.tolist(),network_std=sd.tolist(),patches=len(x),seconds=time.monotonic()-start,regional_area_calibration_applied=False,absolute_coregistration_status=absolute_status,local_validity='Unproven under sensor, quantization and acquisition-date shift. Common grid is not GCP validation. Output is a transfer score, not verified new inundation.')
 path.with_suffix('.json').write_text(json.dumps(record,indent=2,ensure_ascii=False),encoding='utf-8');print(json.dumps(dict(patches=len(x),seconds=record['seconds'],threshold=config['threshold'])),flush=True)
if __name__=='__main__':main()
