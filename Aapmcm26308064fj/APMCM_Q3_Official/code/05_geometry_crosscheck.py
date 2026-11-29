"""Independent metadata/shoreline checks, never a claimed pixel-truth test."""
from pathlib import Path
import json,xml.etree.ElementTree as ET
import numpy as np,pandas as pd
import rasterio as rio
from rasterio.transform import rowcol
from rasterio.warp import transform
from rasterio.features import geometry_mask
from scipy.ndimage import binary_erosion,distance_transform_edt
import geopandas as gpd
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results/geometry_audit';OUT.mkdir(parents=True,exist_ok=True)
folder=ROOT/'data/sar/product';xml=ET.parse(next(folder.glob('*.meta.xml'))).getroot();records=[]
with rio.open(next(folder.glob('*_HH_*.tiff'))) as s:
    for name in ['topLeft','topRight','bottomLeft','bottomRight']:
        node=xml.find(f'imageinfo/corner/{name}');lon=float(node.findtext('longitude'));lat=float(node.findtext('latitude'));x,y=transform('EPSG:4326',s.crs,[lon],[lat]);r,c=rowcol(s.transform,x,y,op=lambda a:a);r,c=float(r[0]),float(c[0]);dr=max(0,-r,r-s.height);dc=max(0,-c,c-s.width)
        records.append(dict(point=name,longitude=lon,latitude=lat,native_row=r,native_col=c,outside_envelope_m=float(np.hypot(dr,dc)*5),interpretation='XML data-footprint corner, not necessarily rectangular product corner'))
pd.DataFrame(records).to_csv(OUT/'sar_xml_corners_in_native_grid.csv',index=False)
D=np.load(ROOT/'results/change/change_arrays.npz');R=ROOT/'results/geography'
with rio.open(R/'roi_valid.tif') as s:
    a=gpd.read_file(ROOT.parent/'APMCM_Q4_Official/data/vectors/六蓝水库_utm49.geojson').to_crs(s.crs)
    lake=geometry_mask(list(a.geometry),(s.height,s.width),s.transform,invert=True)
    # Stored hydrographic polygon predates this event: context, not local truth.
    core=binary_erosion(lake,iterations=3)
    result=dict(lake_polygon_km2=float(lake.sum()*.0004),lake_interior60m_km2=float(core.sum()*.0004),jan_prewater_fraction_in_lake_interior=float(np.mean(D['prewater'][core])),jul7_sar_water_fraction_in_lake_interior=float(np.mean(D['postwater'][core])),jul13_followup_water_fraction_in_lake_interior=float(np.mean(D['followwater'][core])),jan_detected_water_inside_lake_polygon_km2=float(np.sum(D['prewater']&lake)*.0004),jan_detected_water_outside_lake_polygon_km2=float(np.sum(D['prewater']&~lake)*.0004),interpretation='HydroLAKES/GeoDAR context overlap, not pixel-water truth or independent absolute registration accuracy; reservoir may drain after breach')
    from scipy.io import savemat
    savemat(OUT/'context_vectors.mat',dict(lake_mask=lake,lake_outline=np.array(a.geometry.iloc[0].exterior.coords)),do_compression=True)
(OUT/'context_overlap.json').write_text(json.dumps(result,indent=2));print(pd.DataFrame(records).to_string(index=False));print(json.dumps(result,indent=2))
