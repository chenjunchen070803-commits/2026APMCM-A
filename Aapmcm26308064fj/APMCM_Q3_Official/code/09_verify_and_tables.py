"""Checks meaningful spatial/count identities and writes manuscript numbers."""
from pathlib import Path
import json,hashlib,platform,importlib.metadata
import numpy as np,pandas as pd,rasterio as rio
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results/final'
D=dict(np.load(ROOT/'results/change/change_arrays.npz'));Q=dict(np.load(ROOT/'results/q2_transfer/mosaic_primary.npz'));F=json.loads((OUT/'metadata.json').read_text())
S=pd.read_csv(ROOT/'results/change/area_scenarios.csv');T=pd.read_csv(ROOT/'results/q2_transfer/transfer_comparison.csv');C=S[S.scenario=='central'].iloc[0]
checks={}
with rio.open(OUT/'q3_newwater_main.tif') as s:main=s.read(1).astype(bool);grid=(s.shape,s.crs,s.transform)
checks['main_exact_consensus']=bool(np.array_equal(main,D['newcentral'].astype(bool)&Q['p_fused_water'].astype(bool)))
checks['main_not_preexisting']=bool(not np.any(main&D['prewater'].astype(bool)))
checks['main_in_valid_support']=bool(not np.any(main&~Q['valid'].astype(bool)))
checks['local_scenario_nesting']=bool(np.all(~D['newlower'].astype(bool)|D['newcentral']) and np.all(~D['newcentral'].astype(bool)|D['newupper']))
with rio.open(OUT/'q3_change_class.tif') as s:checks['class3_exact_main']=bool(np.array_equal(s.read(1)==3,main))
for f in OUT.glob('*.tif'):
    with rio.open(f) as s:assert (s.shape,s.crs,s.transform)==grid,f'Grid mismatch: {f}'
checks['all_final_grids_identical']=True
checks['set_area_identity']=bool(np.allclose(S.postwater_km2-S.prewater_km2,S.new_total_before_buffer_km2-S.retreat_km2,atol=1e-10))
checks['core_boundary_accounting']=bool(np.allclose(S.new_total_before_buffer_km2,S.new_core_km2+S.new_boundary_excluded_km2,atol=1e-10))
R=T[(T.variant=='pre_cdf_hh')&(T.branch=='p_fused')].iloc[0]
checks['consensus_disagreement_accounting']=bool(abs(C.new_core_km2-R.local_new_core_supported_km2-R.local_new_core_disputed_km2-R.local_new_core_unavailable_km2)<1e-10)
checks['main_area_matches_manifest']=bool(abs(main.sum()*.0004-F['primary_area_km2'])<1e-10)
checks['main_rule_frozen_threshold']=bool(np.array_equal(Q['p_fused_water'].astype(bool),(Q['p_fused']>.5166666666666666)&Q['valid'].astype(bool)))
assert all(checks.values()),checks
v=dict(passed=True,checks=checks,main_pixels=int(main.sum()),main_area_km2=float(main.sum()*.0004),local_central_pixels=int(D['newcentral'].sum()),valid_local_pixels=int(D['common'].sum()),valid_model_pixels=int(Q['valid'].sum()),unknown_not_dry='Separate classification uncertainty and observation-validity layers are preserved')
(OUT/'verification.json').write_text(json.dumps(v,indent=2))
def number(name,value,nd=4):return '\\newcommand{\\'+name+'}{'+f'{value:.{nd}f}'+'}\n'
nums=''.join(number(k,v) for k,v in dict(QThreePre=C.prewater_km2,QThreePost=C.postwater_km2,QThreeRawNew=C.new_total_before_buffer_km2,QThreeRetreat=C.retreat_km2,QThreePersistent=C.persistent_km2,QThreeNet=C.net_change_km2,QThreeBoundary=C.new_boundary_excluded_km2,QThreeLocal=C.new_core_km2,QThreeMain=F['primary_area_km2'],QThreeStrict=F['consensus_lower_area_km2'],QThreeLower=F['local_area_km2']['lower'],QThreeUpper=F['local_area_km2']['upper'],QThreeDispute=R.local_new_core_disputed_km2,QThreeUnavailable=R.local_new_core_unavailable_km2,QThreeRoi=F['roi_area_km2'],QThreeModelValid=F['valid_model_km2']).items())
nums+=number('QThreeMainPercent',100*F['primary_area_km2']/F['roi_area_km2'])
for key,name in [('pre_cdf_hh','CDF'),('pre_linear_hh','Linear'),('pre_cdf_hv','HV')]:nums+=number('QThreePositive'+name,float(T[(T.variant==key)&(T.branch=='p_fused')].model_positive_km2.iloc[0]))
nums+='\\newcommand{\\QThreeMainPixels}{'+f'{int(main.sum()):,}'+'}\n'
(ROOT/'sections/q3_numbers.tex').write_text('% Generated from completed CSV and raster verification.\n'+nums)
table='\\begin{tabular}{@{}lrrr@{}}\\toprule\nEncoding & RF & Area U-Net & Frozen fusion\\\\\\midrule\n'
for key,name in [('pre_cdf_hh','CDF--HH'),('pre_linear_hh','Linear--HH'),('pre_cdf_hv','CDF--HV')]:
    vals=[float(T[(T.variant==key)&(T.branch==b)].model_positive_km2.iloc[0]) for b in ['p_rf','p_nn','p_fused']]
    table+=name+' & '+' & '.join(f'{x:.4f}' for x in vals)+'\\\\\n'
table+='\\bottomrule\\end{tabular}\n';(ROOT/'sections/q3_transfer_table.tex').write_text(table)
role=T[(T.branch=='p_fused')&T.variant.isin(['cdf_hh','pre_cdf_hh'])].copy();role.to_csv(OUT/'optical_role_comparison.csv',index=False)
manifest=dict(python=platform.python_version(),packages={x:importlib.metadata.version(x) for x in ['numpy','scipy','rasterio','pyproj','geopandas','scikit-learn','opencv-python']},code={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted((ROOT/'code').glob('*.py'))},matlab={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted((ROOT/'matlab').glob('*.m'))},source_archives={})
for p in sorted(ROOT.parent.glob('*.zip')):
    if any(x in p.name for x in ['MUX','GF3B']):
        h=hashlib.sha256()
        with p.open('rb') as f:
            for block in iter(lambda:f.read(16*1024*1024),b''):h.update(block)
        manifest['source_archives'][p.name]=dict(bytes=p.stat().st_size,sha256=h.hexdigest())
(OUT/'reproducibility_manifest.json').write_text(json.dumps(manifest,indent=2,ensure_ascii=True))
print(json.dumps(v,indent=2));print('VERIFICATION_COMPLETE')

