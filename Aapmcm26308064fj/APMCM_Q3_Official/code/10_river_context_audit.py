"""Independent supplied-hydrography context; no accuracy or causal labels."""
from pathlib import Path
import json
import numpy as np,pandas as pd,geopandas as gpd,shapely
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results/geometry_audit'
D=dict(np.load(ROOT/'results/change/change_arrays.npz'));Q=dict(np.load(ROOT/'results/q2_transfer/mosaic_primary.npz'))
river=gpd.read_file(ROOT.parent/'APMCM_Q4_Official/data/vectors/River network_utm49.geojson').to_crs(32649)
tree=shapely.STRtree([g for g in river.geometry if g is not None and not g.is_empty]);rows=[]
main=D['newcentral'].astype(bool)&Q['p_fused_water'].astype(bool)
for name,mask in [('main_consensus',main),('local_core',D['newcentral'].astype(bool)),('local_upper',D['newupper'].astype(bool))]:
    y,x=np.where(mask);points=shapely.points(D['x'][y,x],D['y'][y,x]);ix,dist=tree.query_nearest(points,return_distance=True,all_matches=False)
    dist=np.asarray(dist);rows.append(dict(mask=name,pixels=len(dist),area_km2=len(dist)*.0004,median_river_distance_m=float(np.median(dist)),q90_distance_m=float(np.quantile(dist,.9)),within100m_fraction=float(np.mean(dist<=100)),within200m_fraction=float(np.mean(dist<=200)),within400m_fraction=float(np.mean(dist<=400)),interpretation='Proximity to supplied hydrography only; not independent water truth or breach attribution'))
pd.DataFrame(rows).to_csv(OUT/'river_proximity_context.csv',index=False)
print(pd.DataFrame(rows).to_string(index=False))
