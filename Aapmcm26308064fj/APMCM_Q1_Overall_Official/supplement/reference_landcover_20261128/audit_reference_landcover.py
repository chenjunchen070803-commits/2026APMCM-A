"""Independent aggregation, interior-subset and nearest-cell overlay checks."""
import json
import hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import rasterio


def main():
    root=Path(__file__).resolve().parent;w=root.parents[2];out=root/'results'
    t=pd.read_csv(out/'per_tile_reference_class.csv');s=pd.read_csv(out/'reference_class_summary.csv')
    geo=pd.read_csv(out/'georeference_audit.csv');assert len(geo)==330
    assert geo[geo.layer=='sar'].manifest_sar_bounds_error_deg.max()<1e-10
    assert geo.max_corner_center_offset_sar_pixels.max()<.5
    full=t[t.scope=='all_valid'];inner=t[t.scope=='class_interior_3x3']
    assert len(full.id.unique())==110 and len(inner.id.unique())==110
    a=full.set_index(['id','class_code']);b=inner.set_index(['id','class_code'])
    assert (b.valid_pixels<=a.valid_pixels).all() and (b.support_km2<=a.support_km2+1e-12).all()
    assert np.allclose(t.signed_error_km2,t.fp_km2-t.fn_km2,rtol=0,atol=1e-12)
    assert np.allclose(t.signed_error_km2,t.predicted_positive_km2-t.reference_positive_km2,rtol=0,atol=1e-12)
    q2=w/'APMCM_Q2_Official';baseline=json.loads((q2/'results/FROZEN_SELECTION.json').read_text())['base_rf22_development']
    assert abs(full.fp_km2.sum()-baseline['fp_km2'])<1e-10
    assert abs(full.fn_km2.sum()-baseline['fn_km2'])<1e-10
    assert abs(full.groupby('id').signed_error_km2.sum().abs().mean()-baseline['mae_km2'])<1e-12
    for scope in ['all_valid','class_interior_3x3']:
        f=t[t.scope==scope];g=s[(s.scope==scope)&(s.region=='all')]
        for c in ['valid_pixels','tp','fp','fn','support_km2','fp_km2','fn_km2']:
            assert abs(f[c].sum()-g[c].sum())<1e-9,c
    aligned=np.load(out/'reference_classes_on_sar_grid.npz',allow_pickle=False)
    split=pd.read_csv(q2/'data/spatial_split.csv').set_index('id')
    crops={r:root/p for r,p in json.loads((root/'crops/index.json').read_text()).items()}
    spots=[]
    for index in [0,55,109]:
        tile_id=int(aligned['ids'][index]);z=split.loc[tile_id]
        with rasterio.open(w/'APMCM_A/data/attachment1_local'/z.sar_path) as sar:
            rc=[(r,c) for r in [7,61,128,210,248] for c in [7,61,128,210,248]]
            xy=[sar.transform*(c+.5,r+.5) for r,c in rc]
        with rasterio.open(crops[z.region]) as src:sample=np.asarray(list(src.sample(xy)))[:,0]
        values=np.asarray([aligned['classes'][index,r,c] for r,c in rc])
        assert np.array_equal(sample,values)
        spots.append(dict(id=tile_id,independent_nearest_samples=25))
    af=s[(s.region=='all')&(s.scope=='all_valid')].set_index('class_code')
    ai=s[(s.region=='all')&(s.scope=='class_interior_3x3')].set_index('class_code')
    directions=[]
    for code,row in af[af.valid_pixels>0].iterrows():
        other=ai.loc[code]
        directions.append(dict(class_code=int(code),class_name=row.class_name,
                               full_net_km2=row.signed_error_km2,interior_net_km2=other.signed_error_km2,
                               direction_same=bool(np.sign(row.signed_error_km2)==np.sign(other.signed_error_km2)),
                               interior_support_fraction=other.support_km2/row.support_km2))
    result=dict(status='PASS',tiles=110,source_georeference_records=330,
                sar_manifest_max_bound_error_deg=float(geo[geo.layer=='sar'].manifest_sar_bounds_error_deg.max()),
                maximum_optical_center_offset_pixels=float(geo[geo.layer=='optical'].max_corner_center_offset_sar_pixels.max()),
                maximum_label_center_offset_pixels=float(geo[geo.layer=='label'].max_corner_center_offset_sar_pixels.max()),
                independent_nearest_checks=spots,interior_direction_checks=directions,
                baseline_fp_km2=baseline['fp_km2'],baseline_fn_km2=baseline['fn_km2'],baseline_iou=baseline['iou'],
                full_mae_reconstructed_km2=float(full.groupby('id').signed_error_km2.sum().abs().mean()),
                note='Reference2021 map strata only; no temporal truth or causal validation')
    (out/'INDEPENDENT_AUDIT.json').write_text(json.dumps(result,indent=2),encoding='utf-8');print(json.dumps(result,indent=2))


if __name__=='__main__':main()
