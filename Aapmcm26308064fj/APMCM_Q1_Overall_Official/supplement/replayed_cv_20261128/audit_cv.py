"""Independent source-table, fold-separation and saved-model spot checks."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import torch
import numpy as np
import pandas as pd
import joblib
import tifffile
from q2_models import make_features


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--dataset-root',required=True,type=Path)
    a=parser.parse_args()
    root=Path(__file__).resolve().parent; out=root/'results'
    p=json.loads((out/'protocol.json').read_text())
    assert hashlib.sha256((root/'run_cv.py').read_bytes()).hexdigest()==p['source_sha256']
    split=pd.read_csv(root/'spatial_split.csv'); train=split[split.split=='train']
    m=pd.read_csv(out/'membership.csv'); t=pd.read_csv(out/'per_tile.csv')
    support=pd.read_csv(out/'tile_support.csv')
    summary=pd.read_csv(out/'summary.csv',dtype={'fold':str})
    assert set(m.id)==set(train.id) and len(m)==3*551
    assert len(t)==1102 and t.groupby(['model','id']).size().eq(1).all()
    geometry_checks=[]
    for region,g in train.groupby('region'):
        # Derive column rank independently from recorded geographic coordinates.
        coords=np.unique(np.round(g.west,5))
        coordinate_rank=dict(zip(g.id,np.searchsorted(coords,np.round(g.west,5))))
        for fold in range(3):
            z=m[(m.region==region)&(m.fold==fold)]
            assert len(z)==len(g) and z.id.is_unique
            assert z.grid_column.tolist()==[coordinate_rank[k] for k in z.id]
            test_columns=sorted(z[z.role=='test'].grid_column.unique())
            assert test_columns==list(range(min(test_columns),max(test_columns)+1))
            for row in z.itertuples():
                distance=min(abs(row.grid_column-c) for c in test_columns)
                assert row.role==('test' if distance==0 else 'buffer' if distance==1 else 'train')
            geometry_checks.append(dict(region=region,fold=fold,test_columns=[int(x) for x in test_columns]))
    assert m[m.role=='test'].groupby('id').size().eq(1).all()
    for model,g in t.groupby('model'):
        assert set(g.id)==set(train.id)
        assert np.allclose(g.A_pred_km2-g.A_ref_km2,g.fp_km2-g.fn_km2,rtol=0,atol=1e-10)
        z=summary[(summary.fold=='pooled')&(summary.region=='all')&(summary.model==model)].iloc[0]
        tp,fp,fn=[int(g[k].sum()) for k in ['tp','fp','fn']]
        assert abs(tp/(tp+fp+fn)-z.iou)<1e-14
        assert abs(2*tp/(2*tp+fp+fn)-z.f1)<1e-14
        assert abs(tp/(tp+fn)-z.recall)<1e-14
        errors=[abs(float(x)-float(y)) for x,y in zip(g.A_pred_km2,g.A_ref_km2)]
        assert abs(math.fsum(errors)/551-z.area_weighted_MAE_km2)<1e-12
    sample=np.load(out/'sampled_training_pixels.npz',allow_pickle=False)
    for row in support.itertuples():
        j=sample['linear_pixel_indices'][sample['tile_ids']==row.id]
        assert len(j)==len(np.unique(j))==min(192,row.valid_pixels)
    model_spots=[]
    for fold in range(3):
        tile_id=int(m[(m.fold==fold)&(m.role=='test')].id.min())
        z=train[train.id==tile_id].iloc[0]
        o=tifffile.imread(a.dataset_root/z.optical_path)
        s=tifffile.imread(a.dataset_root/z.sar_path)
        y=tifffile.imread(a.dataset_root/z.label_path)==1
        v=~(np.all(o==0,axis=2)&(s==255)); f=make_features(o,s,'cooc').reshape(-1,22)
        mask=sample['tile_ids']==tile_id; j=sample['linear_pixel_indices'][mask]
        assert np.array_equal(f[j],sample['features'][mask])
        assert v.ravel()[j].all() and np.array_equal(y.ravel()[j],sample['labels'][mask])
        for model,n in [('RF7',7),('RF22',22)]:
            rf=joblib.load(out/'models'/f'fold{fold}_{model}.joblib'); rf.n_jobs=1
            pred=rf.predict_proba(f[:,:n])[:,list(rf.classes_).index(True)].reshape(256,256)>.5
            expected=t[(t.fold==fold)&(t.id==tile_id)&(t.model==model)].iloc[0]
            counts=[int((pred&y&v).sum()),int((pred&~y&v).sum()),int((~pred&y&v).sum())]
            assert counts==[int(expected[k]) for k in ['tp','fp','fn']]
            model_spots.append(dict(fold=fold,id=tile_id,model=model,confusion_counts=counts))
    official=root.parents[1]
    source_map=json.loads((official/'SOURCE_MAP.json').read_text())
    for row in source_map['files']:
        assert hashlib.sha256((official/row['path']).read_bytes()).hexdigest()==row['sha256'],row['path']
    pooled=summary[(summary.fold=='pooled')&(summary.region=='all')].set_index('model')
    reduction=100*(1-pooled.loc['RF22','area_weighted_MAE_km2']/pooled.loc['RF7','area_weighted_MAE_km2'])
    result=dict(status='PASS',geometry_checks=geometry_checks,saved_model_spot_checks=model_spots,
                tested_ids_once=551,paired_test_rows=1102,zero_valid_tiles=int((support.valid_pixels==0).sum()),
                valid_pixels=int(support.valid_pixels.sum()),mae_reduction_pct=float(reduction),
                original_source_map_files_unchanged=len(source_map['files']),
                historical_cv_reproduced=False,models_refit_by_audit=False)
    (out/'INDEPENDENT_AUDIT.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
