"""Read-only Q3/Q4 numerical/scale check; write only this isolated review's docs."""
from pathlib import Path
from datetime import datetime, timezone
import json, hashlib
import numpy as np
import pandas as pd
import rasterio as rio

ROOT=Path(__file__).resolve().parents[1]
assert ROOT.name=='APMCM_Final_Review_20261129'
BASE=ROOT.parent;Q3=BASE/'APMCM_Q3_Official';Q4=BASE/'APMCM_Q4_Official';Q5=BASE/'APMCM_Q5_Official'
DOC=ROOT/'docs';DOC.mkdir(exist_ok=True)
sources=[];source_stats={};grid=None;pixel_km2=None

def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()

def read(path):
    global grid,pixel_km2
    sources.append(path)
    source_stats[path]=(path.stat().st_size,path.stat().st_mtime_ns)
    with rio.open(path) as d:
        this=(d.shape,d.crs.to_wkt(),tuple(d.transform))
        if grid is None:
            grid=this;assert d.crs.to_epsg()==32649
            pixel_km2=abs(d.transform.a*d.transform.e)/1e6
        else:assert this==grid,str(path)
        return d.read(1)

roi=read(Q3/'results/geography/roi_valid.tif')>0
valid=(read(Q3/'results/change/common_valid.tif')>0)&roi
B=(read(Q3/'results/change/prewater_mask.tif')>0)&valid
P=(read(Q3/'results/change/postwater_mask.tif')>0)&valid
main=(read(Q3/'results/final/primary_core.tif')>0)&valid
strict=(read(Q3/'results/final/q3_newwater_consensus_lower.tif')>0)&valid
local=(read(Q3/'results/final/q3_newwater_local_central.tif')>0)&valid
upper=(read(Q3/'results/final/q3_newwater_local_upper.tif')>0)&valid
classes=read(Q3/'results/final/q3_change_class.tif')
reason=read(Q3/'results/final/q3_uncertainty_reason.tif')
population=read(Q4/'results/population_people.tif')
assert np.isfinite(population[roi]).all()
N0=P&~B;R=B&~P;persistent=P&B;unknown=(classes==0)&roi
area=lambda m:float(np.count_nonzero(m)*pixel_km2)
S=area(valid)
areas={k:area(v) for k,v in dict(preexisting_reference=B,postwater=P,raw_new=N0,persistent=persistent,retreat=R,consensus=main,strict_consensus=strict,local_central=local,local_upper=upper,unresolved=unknown).items()}
areas['net']=areas['postwater']-areas['preexisting_reference']
percent={k:100*v/S for k,v in areas.items()}
pop={k:float(population[v].sum()) for k,v in dict(main=main,strict=strict,local_central=local,local_upper=upper,unresolved=unknown,all_support=roi).items()}
pop['unresolved_boundary']=float(population[unknown&(reason==1)].sum())
pop['unresolved_model_disagreement']=float(population[unknown&(reason==2)].sum())

paths={k:Q4/'results'/n for k,n in [('units1km','assessment_units.csv'),('units2km','units_2km.csv'),('boundary','boundary_sensitivity.csv'),('conservation','population_conservation.json')]}
paths['transfer']=Q3/'results/q2_transfer/transfer_comparison.csv'
paths['s2']=Q3/'results/near_event/support_audit.csv'
paths['sectors']=Q5/'data/demand_sectors.csv'
sources.extend(paths.values())
for p in paths.values():source_stats[p]=(p.stat().st_size,p.stat().st_mtime_ns)
T1=pd.read_csv(paths['units1km']);T2=pd.read_csv(paths['units2km'])
scale=[]
for name,T,fraction in [('1km',T1,'new_fraction_observed'),('2km',T2,'new_fraction')]:
    scale.append(dict(grid=name,clipped_units=len(T),positive_units=int((T.new_candidate_km2>0).sum()),support_km2=float(T.observed_km2.sum()),candidate_km2=float(T.new_candidate_km2.sum()),population_exposed=float(T.population_new_central.sum()),max_local_share_percent=float(100*T[fraction].max()),mean_unit_share_percent=float(100*T[fraction].mean()),clipped_unit_area_range_km2=[float(T.area_km2.min()),float(T.area_km2.max())]))
transfer=pd.read_csv(paths['transfer']);transfer=transfer[(transfer.branch=='p_fused')&transfer.variant.isin(['pre_cdf_hh','pre_linear_hh','pre_cdf_hv'])]
boundary=pd.read_csv(paths['boundary']);S2=pd.read_csv(paths['s2']);sectors=pd.read_csv(paths['sectors'])
conservation=json.loads(paths['conservation'].read_text())
close=lambda x,y,tol:bool(np.isclose(x,y,atol=tol,rtol=0))
checks=dict(
    same_grid=True,
    area_identity=close(areas['net'],areas['raw_new']-areas['retreat'],1e-12),
    consensus_subset_raw=bool(np.all(~main|N0)),
    strict_nested=bool(np.all(~strict|main)),
    class3_exact_main=bool(np.array_equal(classes==3,main)),
    unresolved_area_accounting=close(areas['raw_new']-areas['consensus'],areas['unresolved'],1e-12),
    unresolved_disjoint_main=bool(not np.any(unknown&main)),
    population_matches_overlay=close(pop['main'],159.11606098331458,1e-9) and close(pop['unresolved'],412.49869348222336,1e-9),
    population_conserved=close(pop['all_support'],conservation['allocated_population'],1e-8),
    source_units_and_2km_conserve_area_population=close(scale[0]['candidate_km2'],scale[1]['candidate_km2'],1e-12) and close(scale[0]['population_exposed'],scale[1]['population_exposed'],1e-9),
    reporting_units_match_rasters=all(close(r['candidate_km2'],areas['consensus'],1e-12) and close(r['population_exposed'],pop['main'],1e-9) and close(r['support_km2'],S,1e-12) for r in scale),
    reported_unit_shares_match_ratios=bool(np.allclose(T1.new_fraction_observed,T1.new_candidate_km2/T1.observed_km2,rtol=0,atol=1e-12) and np.allclose(T2.new_fraction,T2.new_candidate_km2/T2.observed_km2,rtol=0,atol=1e-12)),
    q5_eight_sectors=len(sectors)==8,
    q5_sector_core_conserved=close(sectors.exposed_people_central.sum(),pop['main'],1e-9),
    q5_sector_unknown_conserved=close(sectors.unknown_people.sum(),pop['unresolved'],1e-9),
    q5_sector_upper_conserved=close(sectors.exposed_people_upper.sum(),pop['local_upper'],1e-9),
    q5_priority_interface=bool(np.allclose(sectors.priority,1+2*sectors.assessment_score,rtol=0,atol=1e-12)),
    source_input_sizes_mtimes_unchanged=all((p.stat().st_size,p.stat().st_mtime_ns)==old for p,old in source_stats.items()),
)
assert all(checks.values()),checks
record=dict(passed=True,created_utc=datetime.now(timezone.utc).isoformat(),support=dict(crs='EPSG:32649',shape=list(roi.shape),pixel_area_km2=pixel_km2,valid_km2=S,roi_km2=area(roi)),areas_km2=areas,percent_of_fixed_valid_support=percent,population=pop,reporting_scale=scale,encoding=transfer.to_dict('records'),boundary_sensitivity=boundary.to_dict('records'),s2_support=S2.to_dict('records'),population_conservation=conservation,q5_interface=dict(sectors=len(sectors),reference_rations_72h=float(.25*12*pop['main']),extra_unknown_rations_72h=float(.25*12*pop['unresolved']),priority='1+2*core-exposed-population-weighted Q4 assessment score'),checks=checks,interpretation=dict(regional_share='Candidate area divided by fixed99.962km2 common support. This is the selected frame share.',scales='1km/2km are clipped reporting grids; aggregation conserves extensive quantities, while maximum unit share changes. No rerun of priorities on2km is claimed.',intensity='Source chip-area categories are not adopted as a regional disaster grade; old mechanical extrapolations remain appendix diagnostics.',cdf='Marginal digital-value encoding is neither physical SAR radiometric calibration nor target probability calibration.',validation='No new pixel truth or new local accuracy was generated; S2 is temporally separate observation support.'),sources=[dict(path=str(p),size_bytes=p.stat().st_size,sha256=sha(p)) for p in dict.fromkeys(sources)])
(DOC/'Q3_Q4_CHECK.json').write_text(json.dumps(record,indent=2,ensure_ascii=False),encoding='utf8')
lines=['# Q3/Q4 final-review numerical and scale check','',f"All {len(checks)} checks passed. Generated {record['created_utc']}.",'','## Fixed support and five water-change concepts','',f"Common support {S:.4f} km²; EPSG32649,20m cells. B is January reference/pre-existing water candidate; N0=P\\B is raw newly observed water; Nmain is screened source/local consensus; R=B\\P is mapped retreat; net=A(P)-A(B)=A(N0)-A(R).",'', '| Quantity | km² | % of fixed support |','|---|---:|---:|']
for key in ['preexisting_reference','postwater','raw_new','persistent','retreat','net','consensus','strict_consensus','local_central','local_upper','unresolved']:
    lines.append(f'| {key} | {areas[key]:.4f} | {percent[key]:.6f} |')
lines+=['','The 1.2220 km² consensus is a conditional candidate. CDF adaptation changes input digital distributions, without establishing calibrated SAR units or target probabilities. Source chip-area grade extrapolation is an appendix diagnostic and is not regional disaster grading.','','## Reporting scale','', '| Grid | Clipped units | Candidate km² | Modeled people | Maximum unit share (%) |','|---|---:|---:|---:|---:|']
for r in scale:lines.append(f"| {r['grid']} | {r['clipped_units']} | {r['candidate_km2']:.4f} | {r['population_exposed']:.6f} | {r['max_local_share_percent']:.6f} |")
lines+=['','These are sums and recomputed shares from existing tables. A 2-km priority recalculation or new severity validation was not performed.','','## Exposure and Q5 interface','',f"Core {pop['main']:.6f}; unresolved {pop['unresolved']:.6f}; local upper {pop['local_upper']:.6f} modeled people. Unresolved support is disjoint from the core. Eight-sector core, unresolved and upper totals and priority multipliers agree with the Q5 inputs.",f"The assumed 72-hour requirements are {record['q5_interface']['reference_rations_72h']:.6f} base and {record['q5_interface']['extra_unknown_rations_72h']:.6f} additional unresolved-support ration equivalents.",'','Boundary erosion/dilation, encoding and S2 support are retained exactly in the JSON. S2 is observation support across dates, not a local accuracy test.','','## Sources and scope','','All source rasters/tables were read from the existing Q3/Q4/Q5 projects; their paths, sizes and SHA256 values are in the JSON. Source input sizes and modification times are unchanged across this execution. This executable writes only docs/Q3_Q4_CHECK.json and docs/Q3_Q4_CHECK.md in the isolated project. Associated editorial changes are limited to that project’s concise_content/q3.tex and q4.tex. No original scientific source file, model, graph or parent build script is modified.']
(DOC/'Q3_Q4_CHECK.md').write_text('\n'.join(lines)+'\n',encoding='utf8')
print(json.dumps(dict(passed=True,checks=checks,areas=areas,share_percent=percent['consensus'],population=pop,scale=scale),indent=2))
