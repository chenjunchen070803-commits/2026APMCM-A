"""NEW train-only buffered spatial CV; not reproduction of supplied Stage7 CV."""
import os
os.environ.setdefault('OMP_NUM_THREADS', '2')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import argparse
import hashlib
import json
import time
from pathlib import Path
import torch  # Load before NumPy on this Windows inference environment.
import numpy as np
import pandas as pd
import tifffile
import joblib
from sklearn.ensemble import RandomForestClassifier
from q2_models import make_features


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def write_json(p, obj):
    Path(p).write_text(json.dumps(obj, indent=2, ensure_ascii=False), encoding='utf-8')


def row_area(z):
    a = 6378137.
    e = np.sqrt(1 - (1 - 1 / 298.257223563) ** 2)
    u = np.sin(np.deg2rad(np.linspace(z.north, z.south, 257)))
    f = u / (2 * (1 - e * e * u * u)) + np.arctanh(e * u) / (2 * e)
    return a*a*(1-e*e)*np.deg2rad((z.east-z.west)/256)*np.abs(np.diff(f))/1e6


def read_tile(root, z):
    o = tifffile.imread(root / z.optical_path)
    s = tifffile.imread(root / z.sar_path)
    y = tifffile.imread(root / z.label_path) == 1
    assert o.shape[:2] == s.shape == y.shape == (256, 256)
    assert o.dtype == s.dtype == np.uint8
    v = ~(np.all(o == 0, axis=2) & (s == 255))
    return o, s, y, v


def aggregate(table):
    tp, fp, fn, tn = [int(table[k].sum()) for k in ['tp', 'fp', 'fn', 'tn']]
    reference = float(table.A_ref_km2.sum())
    absolute = float(table.absolute_error_km2.sum())
    support = float(table.S_km2.sum())
    return dict(tiles=len(table), valid_pixels=int(table.valid_pixels.sum()),
                tp=tp, fp=fp, fn=fn, tn=tn,
                iou=tp/max(1, tp+fp+fn), f1=2*tp/max(1, 2*tp+fp+fn),
                precision=tp/max(1, tp+fp), recall=tp/max(1, tp+fn),
                pixel_accuracy=(tp+tn)/max(1, tp+fp+fn+tn),
                area_weighted_MAE_km2=float(table.absolute_error_km2.mean()),
                aggregate_relative_absolute_error=absolute/reference if reference > 0 else None,
                support_normalized_absolute_area_error=absolute/support if support > 0 else None,
                mean_signed_error_km2=float(table.signed_error_km2.mean()),
                total_fp_km2=float(table.fp_km2.sum()), total_fn_km2=float(table.fn_km2.sum()),
                reference_area_km2=reference, valid_support_km2=support,
                zero_reference_tiles=int((table.A_ref_km2 == 0).sum()))


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--dataset-root', required=True, type=Path)
    p.add_argument('--split', type=Path, default=Path(__file__).with_name('spatial_split.csv'))
    p.add_argument('--output-dir', type=Path, default=Path(__file__).with_name('results'))
    p.add_argument('--jobs', type=int, default=2)
    p.add_argument('--wall-budget-seconds', type=int, default=1140)
    a = p.parse_args()
    start = time.monotonic()
    def budget():
        assert time.monotonic()-start < a.wall_budget_seconds, 'Stopped at fixed runtime budget'
    out = a.output_dir
    assert not out.exists(), 'Completed/partial results protected: choose a NEW output directory'
    out.mkdir(parents=True)
    (out/'models').mkdir()
    split = pd.read_csv(a.split)
    train = split[split.split == 'train'].sort_values('id').reset_index(drop=True)
    assert len(train) == 551 and train.id.is_unique
    groups = {}
    for region, g in train.groupby('region'):
        # Verify the supplied column index against actual west/east coordinates.
        c = g.groupby('grid_column').west.agg(['min', 'max']).sort_index()
        assert ((c['max']-c['min']).abs() < 1e-5).all()
        assert np.all(np.diff(c['min']) > 0)
        cols = np.sort(g.grid_column.unique())
        assert np.all(np.diff(cols) == 1)
        groups[region] = [x.tolist() for x in np.array_split(cols, 3)]
    membership = []
    for fold in range(3):
        for z in train.itertuples():
            test_columns = groups[z.region][fold]
            distance = min(abs(int(z.grid_column)-int(c)) for c in test_columns)
            role = 'test' if distance == 0 else ('buffer' if distance <= 1 else 'train')
            membership.append(dict(fold=fold, id=int(z.id), region=z.region,
                                   grid_column=int(z.grid_column), west=z.west, south=z.south,
                                   east=z.east, north=z.north, role=role))
    member = pd.DataFrame(membership)
    test_counts = member[member.role == 'test'].groupby('id').size()
    assert len(test_counts) == 551 and test_counts.eq(1).all()
    protocol = dict(experiment='NEW_20261128_train_only_coordinate_column_CV',
                    distinction='Independent new protocol/results; NOT replay of historical 69.404503% CV',
                    split_sha256=sha(a.split), source_sha256=sha(__file__),
                    feature_source_sha256=sha(Path(__file__).with_name('q2_models.py')),
                    train_tiles=551, opened_splits=['train'],
                    fold_rule='Each region: sorted coordinate-verified grid_columns split into three consecutive np.array_split segments; fold k holds segment k in BOTH regions out. Exclude all non-test columns at distance <=1 from test columns from fitting.',
                    columns=groups, sampling_seed=20261128, forest_seed=20261126,
                    samples_per_tile=192, sample_rule='One shared fixed RNG stream in ascending tile-ID order; sample min(192, valid_count) without replacement. Exact sampled linear pixel indices archived.',
                    forest=dict(n_estimators=16,max_depth=12,min_samples_leaf=10,max_features='sqrt',n_jobs=a.jobs,random_state=20261126),
                    features='RF7=first7 columns of exact cooc22 make_features; RF22=all22. Same sampled pixels for both.',
                    valid='exclude jointly all-four-optical-zero AND SAR255; conditional padding hypothesis',
                    decisions='Positive iff P(class1)>0.5; ties negative; no fold/result/threshold/model selection',
                    area='WGS84 ellipsoidal row integration; within-tile pixel areas weight predicted/reference totals; MAE is unweighted mean across held-out tile absolute area errors, km2',
                    relative='sum absolute tile area errors / sum reference positive areas; zero reference tile FP included in numerator',
                    scope='No calibration, development, historical157 or external tile read; no original weight or result replaced')
    write_json(out/'protocol.json', protocol)
    member.to_csv(out/'membership.csv', index=False)
    write_json(out/'fold_ids.json', {
        str(f): {role: member[(member.fold==f)&(member.role==role)].id.tolist()
                 for role in ['train','test','buffer']} for f in range(3)})
    print('PROTOCOL FROZEN', json.dumps(groups), flush=True)
    print(member.groupby(['fold','region','role']).size().to_string(), flush=True)
    rng = np.random.default_rng(20261128)
    samples, labels, sampled_ids, sampled_pixels, supports = [], [], [], [], []
    for i,z in enumerate(train.itertuples()):
        budget()
        o,s,y,v = read_tile(a.dataset_root,z)
        f = make_features(o,s,'cooc')
        if i == 0:
            assert np.array_equal(f[:,:,:7], make_features(o,s,'base'))
        valid = np.flatnonzero(v.ravel())
        indices = rng.choice(valid, min(192,len(valid)), replace=False)
        samples.append(f.reshape(-1,22)[indices]); labels.append(y.ravel()[indices])
        sampled_ids.extend([z.id]*len(indices)); sampled_pixels.extend(indices.tolist())
        w = np.broadcast_to(row_area(z)[:,None], y.shape)
        supports.append(dict(id=z.id, region=z.region, grid_column=z.grid_column,
                             valid_pixels=int(v.sum()), total_pixels=int(v.size),
                             sampled_pixels=len(indices), positive_valid_pixels=int((y&v).sum()),
                             S_km2=float(w[v].sum()), A_ref_km2=float(w[y&v].sum())))
        if (i+1)%100 == 0: print('SAMPLE FEATURES',i+1,'elapsed',round(time.monotonic()-start,2),flush=True)
    X = np.concatenate(samples); Y = np.concatenate(labels); pixel_ids = np.asarray(sampled_ids)
    assert np.isfinite(X).all()
    np.savez_compressed(out/'sampled_training_pixels.npz',tile_ids=pixel_ids,
                        linear_pixel_indices=np.asarray(sampled_pixels,np.int32),features=X,labels=Y)
    support = pd.DataFrame(supports)
    support.to_csv(out/'tile_support.csv', index=False)
    member.merge(support[['id','valid_pixels','sampled_pixels','positive_valid_pixels','S_km2','A_ref_km2']],on='id',validate='many_to_one').to_csv(out/'membership_with_support.csv',index=False)
    all_metrics, model_meta = [], []
    for fold in range(3):
        budget()
        train_ids = member[(member.fold==fold)&(member.role=='train')].id.to_numpy()
        test_ids = member[(member.fold==fold)&(member.role=='test')].id.to_numpy()
        selected = np.isin(pixel_ids, train_ids)
        assert len(np.unique(Y[selected])) == 2
        models = {}
        for name, n in [('RF7',7),('RF22',22)]:
            budget(); t0 = time.monotonic()
            model = RandomForestClassifier(**protocol['forest']).fit(X[selected,:n],Y[selected])
            joblib.dump(model,out/'models'/f'fold{fold}_{name}.joblib',compress=3)
            models[name] = model
            model_meta.append(dict(fold=fold,model=name,training_tiles=len(train_ids),
                                   sampled_pixels=int(selected.sum()),training_seconds=time.monotonic()-t0))
            print('FIT',fold,name,'seconds',round(time.monotonic()-t0,3),flush=True)
        test = train[train.id.isin(test_ids)]
        for k,z in enumerate(test.itertuples()):
            budget(); o,s,y,v = read_tile(a.dataset_root,z)
            f = make_features(o,s,'cooc').reshape(-1,22)
            w = np.broadcast_to(row_area(z)[:,None], y.shape)
            for name,n in [('RF7',7),('RF22',22)]:
                model = models[name]
                probability = model.predict_proba(f[:,:n])[:,list(model.classes_).index(True)].reshape(y.shape)
                prediction = probability > .5
                tp=prediction&y&v; fp=prediction&~y&v; fn=~prediction&y&v; tn=~prediction&~y&v
                ref=float(w[y&v].sum());pred=float(w[prediction&v].sum())
                fp_area=float(w[fp].sum());fn_area=float(w[fn].sum())
                assert abs((pred-ref)-(fp_area-fn_area)) < 1e-10
                all_metrics.append(dict(fold=fold,id=z.id,region=z.region,model=name,
                                        valid_pixels=int(v.sum()),tp=int(tp.sum()),fp=int(fp.sum()),
                                        fn=int(fn.sum()),tn=int(tn.sum()),A_ref_km2=ref,
                                        A_pred_km2=pred,S_km2=float(w[v].sum()),fp_km2=fp_area,
                                        fn_km2=fn_area,signed_error_km2=pred-ref,
                                        absolute_error_km2=abs(pred-ref)))
            if (k+1)%40==0:print('TEST',fold,k+1,'/',len(test),'elapsed',round(time.monotonic()-start,2),flush=True)
        pd.DataFrame(all_metrics).to_csv(out/'per_tile.csv',index=False)
        pd.DataFrame(model_meta).to_csv(out/'model_training_history.csv',index=False)
    table = pd.DataFrame(all_metrics)
    assert len(table) == 1102 and table.groupby('model').id.nunique().eq(551).all()
    summary = []
    for (fold,model),g in table.groupby(['fold','model']):
        summary.append(dict(fold=str(fold),model=model,region='all',**aggregate(g)))
    for model,g in table.groupby('model'):
        summary.append(dict(fold='pooled',model=model,region='all',**aggregate(g)))
    for (model,region),g in table.groupby(['model','region']):
        summary.append(dict(fold='pooled',model=model,region=region,**aggregate(g)))
    pd.DataFrame(summary).to_csv(out/'summary.csv',index=False)
    counts = member.merge(support,on=['id','region','grid_column'],validate='many_to_one').groupby(['fold','region','role']).agg(tiles=('id','size'),valid_pixels=('valid_pixels','sum'),sampled_pixels=('sampled_pixels','sum'),support_km2=('S_km2','sum'),reference_km2=('A_ref_km2','sum')).reset_index()
    counts.to_csv(out/'fold_support_counts.csv',index=False)
    write_json(out/'COMPLETE.json',dict(status='complete',wall_seconds=time.monotonic()-start,
                                      opened_splits=['train'],original_weights_changed=False,
                                      old_cv_reproduced=False,pooled=[r for r in summary if r['fold']=='pooled' and r['region']=='all']))
    print(pd.DataFrame(summary).to_string(index=False),flush=True)
    print('COMPLETE elapsed',time.monotonic()-start,flush=True)


if __name__ == '__main__':
    main()
