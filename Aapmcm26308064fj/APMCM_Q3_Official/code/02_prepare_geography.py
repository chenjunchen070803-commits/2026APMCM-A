"""Real GF3B GEC + MUX RPC/DEM resampling on a shared UTM49 grid.

No map reference is assigned to raw MUX pixels. Ground coordinates and sampled
DEM height are projected through the supplied RPC, then bilinearly sampled.
SAR is scene-relative log-DN power, explicitly not calibrated sigma0.
"""
from pathlib import Path
import json,hashlib,xml.etree.ElementTree as ET
import numpy as np
import rasterio as rio
from rasterio.warp import reproject,Resampling,transform_bounds,transform as crstransform
from rasterio.transform import from_origin,RPCTransformer
from rasterio.windows import from_bounds,Window
from scipy.ndimage import map_coordinates
from scipy.io import savemat
from rasterio.features import geometry_mask

ROOT=Path(__file__).resolve().parents[1]; BASE=ROOT.parent/'APMCM_A/data/hengzhou'
GIS=ROOT.parent/'APMCM_Q4_Official/data'
OUT=ROOT/'results/geography';OUT.mkdir(parents=True,exist_ok=True)
CRS='EPSG:32649';RES=20.
BBOX=(109.22,22.88,109.30,22.99)
b=transform_bounds('EPSG:4326',CRS,*BBOX,densify_pts=31)
left,bottom,right,top=np.array([np.floor(b[0]/RES),np.floor(b[1]/RES),np.ceil(b[2]/RES),np.ceil(b[3]/RES)])*RES
W,H=int(round((right-left)/RES)),int(round((top-bottom)/RES));AFF=from_origin(left,top,RES,RES)
xx,yy=np.meshgrid(left+(np.arange(W)+.5)*RES,top-(np.arange(H)+.5)*RES)
lon,lat=crstransform(CRS,'EPSG:4326',xx.ravel(),yy.ravel());lon=np.array(lon).reshape(H,W);lat=np.array(lat).reshape(H,W)
aoi=json.loads((GIS/'study_aoi_wgs84.geojson').read_text(encoding='utf-8-sig'))
geom=[f['geometry'] for f in aoi['features']]
from rasterio.warp import transform_geom
utmgeom=[transform_geom('EPSG:4326',CRS,g) for g in geom]
roi=geometry_mask(utmgeom,(H,W),AFF,invert=True)

def write(name,a,nodata=None,description=None):
    a=np.asarray(a);a=a[None] if a.ndim==2 else a
    with rio.open(OUT/name,'w',driver='GTiff',width=W,height=H,count=len(a),dtype=a.dtype,crs=CRS,transform=AFF,nodata=nodata,compress='deflate',tiled=True) as d:
        d.write(a)
        if description:d.update_tags(description=description)

def warp_file(p,method=Resampling.bilinear,nodata=np.nan):
    with rio.open(p) as s:
        a=np.full((H,W),nodata,dtype='float32')
        reproject(rio.band(s,1),a,src_transform=s.transform,src_crs=s.crs,src_nodata=s.nodata,dst_transform=AFF,dst_crs=CRS,dst_nodata=nodata,resampling=method,num_threads=2)
        return a,dict(path=str(p),crs=s.crs.to_wkt(),transform=list(s.transform),nodata=s.nodata)

demfile=next((GIS/'source').rglob('*.img'));dem,deminfo=warp_file(demfile)
assert np.isfinite(dem[roi]).all(),'DEM lacks ROI coverage'
gy,gx=np.gradient(dem,RES,RES);slope=np.degrees(np.arctan(np.hypot(gx,gy))).astype('float32')
write('dem_m.tif',dem,np.nan);write('slope_deg.tif',slope,np.nan);write('roi_valid.tif',roi.astype('uint8'),0)
lulcfile=next((GIS/'source').rglob('LULC10m_2025.tif'));lulc,lulcinfo=warp_file(lulcfile,Resampling.nearest,nodata=15);write('lulc_2025_code.tif',lulc.astype('uint8'),15)

records=[];images={};sar={}
for pol in ['HH','HV']:
    p=next((ROOT/'data/sar/product').glob(f'*_{pol}_*.tiff'))
    with rio.open(p) as s:
        bb=transform_bounds(CRS,s.crs,left,bottom,right,top,densify_pts=31)
        win=from_bounds(*bb,s.transform).round_offsets().round_lengths();win=Window(win.col_off-8,win.row_off-8,win.width+16,win.height+16)
        dn=s.read(1,window=win,boundless=True,fill_value=0).astype('float32');valid=(dn>0)&(dn<65535)
        power=np.where(valid,dn*dn,np.nan);v=np.full((H,W),np.nan,dtype='float32')
        reproject(power,v,src_transform=s.window_transform(win),src_crs=s.crs,src_nodata=np.nan,dst_transform=AFF,dst_crs=CRS,dst_nodata=np.nan,resampling=Resampling.average,num_threads=2)
        log=10*np.log10(v);sar[pol]=log
        write(f'sar_{pol.lower()}_logdn_power.tif',log,np.nan,'10log10(mean(DN^2)), scene-relative, NOT calibrated sigma0 dB')
        records.append(dict(sensor='GF3B',polarization=pol,date='2026-07-07',path=str(p),crs=s.crs.to_wkt(),transform=list(s.transform),native_shape=list(s.shape),native_sampling_m=5,nominal_resolution_m=10,source_nodata=s.nodata,operational_invalid='DN=0 or 65535 excluded; source NoData tag absent',dn_quantiles=np.quantile(dn[valid],[0,.01,.5,.99,1]).tolist(),rpc=False))

pair=BASE/'mux_pair_20261128'
for role,code in [('before','860273'),('after','934084')]:
    p=next(pair.rglob(f'*L1A0000{code}.tiff'))
    with rio.open(p) as s:
        assert s.rpcs is not None and s.crs is None
        with RPCTransformer(s.rpcs) as rpc:
            rows,cols=rpc.rowcol(lon.ravel(),lat.ravel(),zs=dem.ravel(),op=lambda v:v)
            # RPC returns corner coordinates; scipy array indices address centers.
            rows=np.array(rows).reshape(H,W)-.5;cols=np.array(cols).reshape(H,W)-.5
            r0=max(0,int(np.floor(np.nanmin(rows)))-4);r1=min(s.height,int(np.ceil(np.nanmax(rows)))+5)
            c0=max(0,int(np.floor(np.nanmin(cols)))-4);c1=min(s.width,int(np.ceil(np.nanmax(cols)))+5)
            raw=s.read(window=Window(c0,r0,c1-c0,r1-r0));arr=np.stack([map_coordinates(a.astype('float32'),[rows-r0,cols-c0],order=1,mode='constant',cval=np.nan) for a in raw])
            # Round-trip tests RPC mathematics only, not independent absolute accuracy.
            rr=np.array([100.,s.height/2,s.height-100]);cc=np.array([100.,s.width/2,s.width-100]);hs=np.array([50.,100.,200.])
            lo,la=rpc.xy(rr,cc,zs=hs,offset='center');rp,cp=rpc.rowcol(lo,la,zs=hs,op=lambda v:v)
            roundtrip=np.hypot(np.array(rp)-rr-.5,np.array(cp)-cc-.5)
        images[role]=arr
        valid=np.isfinite(arr).all(axis=0)&(arr.max(axis=0)>0)&roi
        write(f'mux_{role}_rpc_dem_channels.tif',arr,np.nan,'Storage channels 1..4; RPC + sampled DEM; uncalibrated uint8-derived DN')
        write(f'mux_{role}_geometric_valid.tif',valid.astype('uint8'),0)
        records.append(dict(sensor='CB04A-MUX',role=role,path=str(p),date='2026-01-08' if role=='before' else '2026-07-13',raw_crs=None,rpc=True,rpc_coefficients=s.rpcs.to_gdal(),rpc_roundtrip_pixel_residual=roundtrip.tolist(),resampling='bilinear inverse ground-to-image RPC; DEM per target cell',geometric_valid_pixels=int(valid.sum()),physical_band_map='not provided by local tags; any standard B/G/R/NIR mapping is an explicit assumption',radiometry='stored DN, not surface reflectance'))

arrays=dict(before=images['before'],after=images['after'],hh=sar['HH'],hv=sar['HV'],dem=dem,slope=slope,lulc=lulc,roi=roi,lon=lon,lat=lat,x=xx,y=yy)
np.savez_compressed(OUT/'aligned_arrays.npz',**arrays)
savemat(OUT/'aligned_preview.mat',{**arrays,'resolution_m':RES},do_compression=True)
meta=dict(crs=CRS,resolution_m=RES,width=W,height=H,transform=list(AFF),bounds_utm=[left,bottom,right,top],roi_bounds_wgs84=list(BBOX),roi_pixels=int(roi.sum()),roi_area_km2=float(roi.sum()*RES**2/1e6),dates=dict(before='2026-01-08',sar_after='2026-07-07',optical_followup='2026-07-13'),time_zone='not explicitly supplied in XML',sar_processing='GEC geometric correction; not independently terrain-accuracy validated',optical_processing='RPC/DEM orthorectification; cross-date registration audit follows',dem=deminfo,lulc=lulcinfo,sources=records)
(OUT/'grid_metadata.json').write_text(json.dumps(meta,indent=2,ensure_ascii=True))
print(json.dumps({k:meta[k] for k in ['crs','width','height','roi_area_km2','dates']},indent=2))
print('GEOGRAPHY_COMPLETE',flush=True)
