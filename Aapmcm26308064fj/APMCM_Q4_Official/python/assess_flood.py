"""Question 4: source-backed, support-aware flood exposure and priority assessment."""
from pathlib import Path
import argparse,json,hashlib
import numpy as np,pandas as pd
import rasterio
from rasterio import features
from scipy.stats import rankdata,spearmanr
from scipy.ndimage import binary_dilation,binary_erosion
from scipy.io import savemat,loadmat
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results'
def scale(x):
 x=np.asarray(x,float);lo=np.nanmin(x);hi=np.nanmax(x);return np.zeros_like(x) if hi-lo<1e-12 else (x-lo)/(hi-lo)
def entropy_weight(X):
 Z=np.column_stack([scale(X[:,k]) for k in range(X.shape[1])]);s=Z.sum(0);p=np.divide(Z,s,out=np.zeros_like(Z),where=s>0);e=-(p*np.log(np.maximum(p,1e-15))).sum(0)/np.log(max(2,len(X)));d=np.where(s>0,1-e,0);return d/d.sum() if d.sum()>0 else np.ones(X.shape[1])/X.shape[1]
def run(class_raster):
 with rasterio.open(class_raster) as d:C=d.read(1);tf=d.transform;profile=d.profile;assert(d.crs.to_epsg()==32649)
 with rasterio.open(OUT/'assessment_unit_id.tif') as d:U=d.read(1);assert(d.transform==tf and d.shape==C.shape)
 with rasterio.open(OUT/'population_people.tif') as d:P=d.read(1)
 base=loadmat(OUT/'static_maps.mat');roi=base['roi'].astype(bool);L=base['lulc'];DEM=base['dem'];assert(set(np.unique(C[roi])).issubset({0,1,2,3,4}))
 change=ROOT.parent/'APMCM_Q3_Official/results/change';final=ROOT.parent/'APMCM_Q3_Official/results/final'
 with rasterio.open(change/'common_valid.tif') as d:known=(d.read(1)>0)&roi
 with rasterio.open(final/'q3_newwater_consensus_lower.tif') as d:new_lower=(d.read(1)>0)&roi
 with rasterio.open(final/'primary_core.tif') as d:new=(d.read(1)>0)&roi
 with rasterio.open(change/'newwater_central.tif') as d:local_central=(d.read(1)>0)&roi
 with rasterio.open(change/'newwater_upper.tif') as d:new_upper=(d.read(1)>0)&roi
 with rasterio.open(change/'postwater_mask.tif') as d:water=(d.read(1)>0)&roi
 assert np.array_equal((C==3)&roi,new),'Q3 class-3/main-core mismatch: use the frozen final interface'
 assert np.all(new_lower<=new) and np.all(new<=new_upper),'Candidate scenario masks are not nested'
 unknown=(C==0)&roi;no_observation=(~known)&roi;area=abs(tf.a*tf.e)/1e6
 with rasterio.open(final/'q3_uncertainty_reason.tif') as d:reason=d.read(1)
 pd.DataFrame([dict(reason=k,area_km2=float(np.sum(unknown&(reason==k))*area),modeled_population=float(P[unknown&(reason==k)].sum()),all_reason_area_km2=float(np.sum(roi&(reason==k))*area)) for k in [1,2,3]]).to_csv(OUT/'uncertainty_support.csv',index=False)
 roads=pd.read_csv(OUT/'road_samples.csv');roads['water']=water[roads.row,roads.col];roads['new']=new[roads.row,roads.col];roads['unknown']=unknown[roads.row,roads.col];roads.to_csv(OUT/'road_water_samples.csv',index=False)
 static=pd.read_csv(OUT/'units_static.csv');records=[];low_cut=float(np.nanquantile(DEM[roi],.2))
 for s in static.itertuples():
  m=U==s.unit;rd=roads[roads.unit==s.unit];obs=np.sum(m&known)*area;tot=m.sum()*area;an=np.sum(m&new)*area;au=np.sum(m&unknown)*area;roadtot=rd.length_m.sum()/1000;roadwet=rd.loc[rd.water,'length_m'].sum()/1000;roadunk=rd.loc[rd.unknown,'length_m'].sum()/1000
  records.append(dict(**s._asdict(),observed_km2=obs,coverage=obs/tot,new_candidate_km2=an,unknown_km2=au,new_fraction_observed=an/obs if obs else np.nan,new_fraction_lower=np.sum(m&new_lower)*area/tot,new_fraction_upper=np.sum(m&(new_upper|no_observation))*area/tot,population_new_central=float(P[m&new].sum()),population_unknown=float(P[m&unknown].sum()),population_new_lower=float(P[m&new_lower].sum()),population_new_upper=float(P[m&(new_upper|no_observation)].sum()),built_new_km2=np.sum(m&new&(L==7))*area,crop_new_km2=np.sum(m&new&(L==5))*area,road_km=roadtot,road_water_km=roadwet,road_unknown_km=roadunk,road_water_ratio=roadwet/roadtot if roadtot else 0,low_elevation_fraction=np.sum(m&(DEM<=low_cut))/m.sum(),assessed=obs/tot>=.5))
 T=pd.DataFrame(records).drop(columns=['Index'],errors='ignore');protocol=json.loads((ROOT.parent/'APMCM_Q2_Official/data/EXPERIMENT_PROTOCOL.json').read_text('utf8'));thresholds=np.array(protocol['fraction_thresholds']);T['relative_extent_level']=1+np.sum(T.new_fraction_observed.to_numpy()[:,None]>=thresholds,axis=1);eligible=T.assessed.to_numpy();T['hazard']=0.;T['exposure']=0.;T['vulnerability']=0.;T['priority']=np.nan;T['entropy_priority']=np.nan
 ix=np.flatnonzero(eligible);z=T.iloc[ix];H=.5*scale(z.new_candidate_km2)+.5*scale(z.new_fraction_observed);E=.6*scale(np.log1p(z.population_new_central))+.25*scale(z.built_new_km2)+.15*scale(z.road_water_km);V=.5*z.low_elevation_fraction.to_numpy()+.5*z.road_water_ratio.to_numpy();D=H*(.5+.35*E+.15*V)
 T.loc[eligible,['hazard','exposure','vulnerability','priority']]=np.column_stack([H,E,V,D]);T['disaster_priority_grade']=np.where(eligible,1+np.sum(T.priority.to_numpy()[:,None]>=np.array([.1,.3,.6]),axis=1),np.nan);T['rank']=T.priority.rank(ascending=False,method='min');T['status']=np.where(T.assessed,'assessed','insufficient_common_observation')
 grade_rows=[]
 for mult in [.8,1.,1.2]:
  grade=1+np.sum(D[:,None]>=np.array([.1,.3,.6])*mult,axis=1)
  for k in range(1,5):
   zz=T.iloc[ix[grade==k]];grade_rows.append(dict(threshold_multiplier=mult,grade=k,units=len(zz),area_km2=zz.area_km2.sum(),primary_exposed_people=zz.population_new_central.sum(),priority_thresholds=' '.join(map(str,np.array([.1,.3,.6])*mult))))
 pd.DataFrame(grade_rows).to_csv(OUT/'grade_sensitivity.csv',index=False)
 X=np.column_stack([z.new_candidate_km2,z.new_fraction_observed,np.log1p(z.population_new_central),z.built_new_km2,z.road_water_km,V]);ew=entropy_weight(X);Z=np.column_stack([scale(X[:,k]) for k in range(X.shape[1])]);T.loc[eligible,'entropy_priority']=Z@ew
 schemes={'balanced':[.5,.35,.15],'equal_blocks':[1/3]*3,'population_exposure_emphasis':[.4,.5,.1],'terrain_access_emphasis':[.4,.25,.35]};sr=[];baseline_order=np.argsort(-D);K=min(10,len(D));top=baseline_order[:K];rng=np.random.default_rng(20261128);ranks=[]
 for name,w in schemes.items():
  d=H*(w[0]+w[1]*E+w[2]*V);rank=rankdata(-d,method='min');rho=spearmanr(D,d).statistic if np.std(d)>0 and np.std(D)>0 else 1.;sr.append(dict(scheme=name,w_hazard=w[0],w_exposure=w[1],w_vulnerability=w[2],spearman=rho,top10_overlap=len(set(np.argsort(-d)[:K])&set(top))/K));T[name+'_rank']=np.nan;T.loc[eligible,name+'_rank']=rank
 for draw,w in enumerate(rng.dirichlet(np.array([.5,.35,.15])*50,1000)):
  d=H*(w[0]+w[1]*E+w[2]*V);ranks.append(rankdata(-d,method='min'))
 ranks=np.array(ranks);T['rank_q05']=np.nan;T['rank_q95']=np.nan;T['top10_probability']=np.nan;T.loc[eligible,'rank_q05']=np.quantile(ranks,.05,axis=0);T.loc[eligible,'rank_q95']=np.quantile(ranks,.95,axis=0);T.loc[eligible,'top10_probability']=np.mean(ranks<=K,axis=0)
 pd.DataFrame(sr).to_csv(OUT/'weight_sensitivity.csv',index=False);pd.DataFrame(dict(feature=['new_area','new_fraction','log_exposed_population','built_exposure','road_water_overlap','vulnerability'],weight=ew)).to_csv(OUT/'entropy_weights.csv',index=False)
 # Pixel-boundary perturbation, retaining known support and excluding pre-existing water.
 stress=[]
 for name,mask in [('Q3_consensus_lower',new_lower),('Q3_primary',new),('Q3_local_central',local_central),('Q3_local_upper',new_upper),('eroded20m',binary_erosion(new)&known),('dilated20m',binary_dilation(new)&known&(C!=2))]:stress.append(dict(scenario=name,new_candidate_km2=np.sum(mask&roi)*area,population_exposed=float(P[mask&roi].sum()),built_exposed_km2=np.sum(mask&roi&(L==7))*area))
 pd.DataFrame(stress).to_csv(OUT/'boundary_sensitivity.csv',index=False)
 # 2km aggregation preserves extensive quantities before recomputing ratios.
 T['grid2_x']=np.floor(T.grid_x/2).astype(int);T['grid2_y']=np.floor(T.grid_y/2).astype(int);cols=['area_km2','observed_km2','new_candidate_km2','unknown_km2','population','population_new_central','population_unknown','built_new_km2','crop_new_km2','road_km','road_water_km'];C2=T.groupby(['grid2_x','grid2_y'])[cols].sum().reset_index();C2['coverage']=C2.observed_km2/C2.area_km2;C2['new_fraction']=C2.new_candidate_km2/C2.observed_km2.replace(0,np.nan);C2.to_csv(OUT/'units_2km.csv',index=False)
 # Eight fixed geographic sectors for operational demand aggregation.
 bb=profile['transform'];xs=bb.c+(np.arange(U.shape[1])+.5)*bb.a;ys=bb.f+(np.arange(U.shape[0])+.5)*bb.e;colbin=np.minimum(1,((xs-xs.min())/(xs.max()-xs.min()+1e-9)*2).astype(int));rowbin=np.minimum(3,((ys.max()-ys)/(ys.max()-ys.min()+1e-9)*4).astype(int));sector=(rowbin[:,None]*2+colbin[None,:]+1).astype('int16');sector[~roi]=0
 sectors=[]
 for j in range(1,9):
  m=sector==j;people=float(P[m].sum());affected=float(P[m&new].sum());unk=float(P[m&unknown].sum());rr,cc=np.where(m);sectors.append(dict(zone=j,population=people,exposed_people_central=affected,exposed_people_lower=float(P[m&new_lower].sum()),unknown_people=unk,exposed_people_upper=float(P[m&(new_upper|no_observation)].sum()),new_candidate_km2=np.sum(m&new)*area,area_km2=np.sum(m)*area,observed_fraction=np.sum(m&known)/m.sum(),x_center=float(np.average(xs[cc],weights=P[m]+1e-5)),y_center=float(np.average(ys[rr],weights=P[m]+1e-5))))
 S=pd.DataFrame(sectors);S['exposed_people_local_central']=[float(P[(sector==j)&local_central].sum()) for j in range(1,9)];priority_map=np.zeros(U.shape);lookup=dict(zip(T.unit,T.priority.fillna(0)));
 for uid,value in lookup.items():priority_map[U==uid]=value
 S['assessment_score']=[float(np.sum(priority_map[(sector==j)&new]*P[(sector==j)&new])/max(P[(sector==j)&new].sum(),1e-12)) for j in range(1,9)];S['priority']=1+2*S.assessment_score;S.to_csv(OUT/'rescue_sectors.csv',index=False)
 assert abs(S.population.sum()-P[roi].sum())<1e-6;assert abs(T.population_new_central.sum()-P[new&roi].sum())<1e-6
 T.to_csv(OUT/'assessment_units.csv',index=False);T.sort_values('priority',ascending=False).head(15).to_csv(OUT/'priority_top15.csv',index=False)
 maps={};
 for key in ['priority','disaster_priority_grade','population_new_central','new_fraction_observed','coverage','rank','top10_probability']:
  a=np.full(U.shape,np.nan);lookup=dict(zip(T.unit,T[key]));
  for uid,value in lookup.items():a[U==uid]=value
  maps[key]=a
 savemat(OUT/'assessment_maps.mat',dict(**maps,sector=sector,classification=C,primary_core=new,roi=roi,x=xs,y=ys,road_x=roads.x.to_numpy(),road_y=roads.y.to_numpy(),road_water=roads.water.to_numpy(),unit_x=T.x_center.to_numpy(),unit_y=T.y_center.to_numpy()))
 for name,array in [('priority_score',maps['priority']),('population_primary_exposure',P*new),('new_fraction_observed',maps['new_fraction_observed'])]:
  a=np.where(roi,array,-9999).astype('float32')
  with rasterio.open(OUT/(name+'.tif'),'w',**dict(profile,count=1,dtype='float32',nodata=-9999,compress='deflate')) as d:d.write(a,1)
 lookup=T.drop(columns=['Index'],errors='ignore').set_index('unit').to_dict('index');geo=[]
 for geometry,uid in features.shapes(U.astype('int16'),mask=roi,transform=tf):
  props=lookup[int(uid)].copy();props['unit']=int(uid);props={k:(None if pd.isna(v) else v.item() if isinstance(v,np.generic) else v) for k,v in props.items()};geo.append(dict(type='Feature',geometry=geometry,properties=props))
 (OUT/'assessment_units_utm49.geojson').write_text(json.dumps(dict(type='FeatureCollection',crs=dict(type='name',properties=dict(name='EPSG:32649')),features=geo)),encoding='utf8')
 with rasterio.open(OUT/'rescue_sector_id.tif','w',**dict(profile,count=1,dtype='int16',nodata=0,compress='deflate')) as d:d.write(sector,1)
 summary=dict(class_raster=str(Path(class_raster).resolve()),class_sha256=hashlib.sha256(Path(class_raster).read_bytes()).hexdigest(),roi_area_km2=float(roi.sum()*area),common_observed_km2=float(known.sum()*area),unknown_km2=float(unknown.sum()*area),new_candidate_km2=float((new&roi).sum()*area),modeled_population=float(P[roi].sum()),modeled_population_exposed_lower=float(P[new&roi].sum()),modeled_population_on_unknown=float(P[unknown].sum()),built_new_km2=float(np.sum(new&roi&(L==7))*area),crop_new_km2=float(np.sum(new&roi&(L==5))*area),road_water_overlap_km=float(roads.loc[roads.water,'length_m'].sum()/1000),assessment_units=len(T),assessed_units=int(eligible.sum()),low_elevation_cut_m=low_cut,facility_records_in_aoi=0,primary_weight=[.5,.35,.15],weight_draws=1000,thresholds_from_q2='fraction component only; absolute tile-area thresholds not transferred across assessment support',observed_vs_assumed='Imagery/GIS/WorldPop are source-backed; scores, geographic units, resource needs and weights are model assumptions.')
 summary.pop('modeled_population_exposed_lower',None);summary.update(modeled_population_exposed_lower=float(P[new_lower&roi].sum()),modeled_population_exposed_central=float(P[new&roi].sum()),modeled_population_exposed_upper=float(P[new_upper&roi].sum()),classification_unresolved_km2=float(np.sum((C==0)&known)*area),no_observation_km2=float(no_observation.sum()*area),population_semantics='WorldPop Global2 2025 constrained settlement-support population, not a count of displaced people; source NoData is not field-verified zero population.')
 (OUT/'assessment_summary.json').write_text(json.dumps(summary,indent=2),encoding='utf8');print(json.dumps(summary,indent=2))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--class-raster',required=True);args=p.parse_args();run(args.class_raster)

