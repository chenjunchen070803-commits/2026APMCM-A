"""Write inspectable Q3 source provenance and a compact verified delivery ZIP.

Raw source archives remain beside the projects. No scientific output changes.
"""
from pathlib import Path
from datetime import datetime,timezone
import json,hashlib,zipfile

Q3=Path(__file__).resolve().parents[1];BASE=Q3.parent

def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(16*1024*1024),b''):h.update(block)
    return h.hexdigest()

def record(p):
    assert p.is_file(),p
    return dict(path=p.relative_to(BASE).as_posix(),absolute_path=str(p.resolve()),size_bytes=p.stat().st_size,sha256=sha(p))

archive_paths=sorted(p for p in BASE.glob('*.zip') if ('MUX-' in p.name or 'GF3B_after' in p.name))
assert len(archive_paths)==3
restore=json.loads((BASE/'root_review/mux_input_restore_verification.json').read_text(encoding='utf8'))
selected=[]
for r in restore:
    p=BASE/r['path'];assert p.is_file()
    selected.append(dict(role=r['role'],date='2026-01-08' if r['role']=='before' else '2026-07-13',role_in_q3='main pre-optical and January water reference' if r['role']=='before' else 'follow-up context and temporal-role stress only',product_code=r['product_code'],files=[record(f) for f in sorted(p.parent.iterdir()) if f.is_file()],restore_verification=r))
frozen=BASE/'APMCM_Q2_Official/results/FROZEN_SELECTION.json';F=json.loads(frozen.read_text())
models={}
for label,name in [('rf','rf22.joblib'),('ordinary','normalized_unet.pt'),('area','area_unet.pt')]:
    models[label]=record(BASE/'APMCM_Q2_Official/models'/name)
    assert models[label]['sha256']==F['model_sha256'][label]
final=json.loads((Q3/'results/final/metadata.json').read_text())
final_rasters=[record(p) for p in sorted((Q3/'results/final').glob('*.tif'))]
for r in final_rasters:
    old=final['files'][Path(r['path']).name]
    assert r['sha256']==(old['sha256'] if isinstance(old,dict) else old)
S2=BASE/'shared_external/sentinel2'
s2_paths=sorted(p for p in S2.rglob('*') if p.is_file())
scripts=[BASE/n for n in ['PREPARE_RAW_MUX.py','REBUILD_ALL.ps1','root_review/fetch_sentinel_evidence.py','root_review/search_near_event_sentinel.py','root_review/check_sentinel_local_cloud.py']]
sar_files=sorted((Q3/'data/sar/product').glob('*'))
sar_selected=[record(p) for p in sar_files if p.is_file() and (p.suffix.lower() in ['.xml','.tiff'])]
manifest=dict(schema='APMCM_Q3_source_provenance_v1',generated_utc=datetime.now(timezone.utc).isoformat(),workspace_root=str(BASE),q3_interface_version=final['version'],interpretation='Frozen model/local consensus candidate; separate Sentinel-2 observations show limited corroboration. No local truth-based accuracy assertion.',source_archives=[record(p) for p in archive_paths],selected_mux_products=selected,selected_sar_product=dict(date='2026-07-07',product='GF3B_MH1_FSII_024323_E109.6_N23.2_20260707_L2_HHHV_L20001476793',files=sar_selected),frozen_q2=dict(selection=record(frozen),weights=models,fusion=F['map'],regional_area_calibration_applied=False),final_rasters=final_rasters,final_metadata=record(Q3/'results/final/metadata.json'),sentinel2=dict(source_root=str(S2),files=[record(p) for p in s2_paths],processing_scripts=[record(p) for p in scripts if 'sentinel' in p.name],primary_support='SCL6 on strict SCL4/5/6 clear support with40m bad-pixel buffer'),rebuild_support=[record(p) for p in scripts],q3_code=[record(p) for folder,pattern in [('code','*.py'),('matlab','*.m')] for p in sorted((Q3/folder).glob(pattern))],external_dependencies=['APMCM_Q2_Official frozen models, Python inference entry and training CDF','APMCM_Q4_Official/data DEM, LULC and historical lake vector','APMCM_A/data/hengzhou/mux_pair_20261128 selected MUX; restore via PREPARE_RAW_MUX.py --extract','Three original source ZIPs remain adjacent to project directories'],delivery_policy='Q3_Source.zip includes manuscript, five figure sets, final rasters, required plotting MAT/verification NPZ, retained CSV/JSON/derived TIFF, selected small XML/RPC metadata and S2 support. Large raw SAR/MUX TIFF/archive data, virtual environments, cache folders and after-optical temporary NPZ are excluded.')
target=Q3/'reproducibility_manifest.json';target.write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf8')
(BASE/'Q3_reproducibility_manifest.json').write_bytes(target.read_bytes())

files=set()
for name in ['code','matlab','sections','texdeps','figures','docs']:
    files.update(p for p in (Q3/name).rglob('*') if p.is_file() and p.name not in ['package_verification.json','TEST_POINT_SIZE.m','point_size_test.log','test_render.png'] and not p.name.endswith('_point_test.pdf') and not any(k in p.parts for k in ['__pycache__','.venv','cache']))
for pattern in ['*.tex','*.cls','*.cfg','*.ps1','*.md','main.pdf','reproducibility_manifest.json']:
    files.update(Q3.glob(pattern))
# Retain all current tables/manifests and derived rasters, without stale v1 trees.
files.update(p for p in (Q3/'results').rglob('*') if p.is_file() and 'archive_v1_afteropt' not in p.parts and p.suffix.lower() in ['.csv','.json','.tif'])
required=[Q3/'results/change/q3_figure_data.mat',Q3/'results/final/q3_final_figure_data.mat',Q3/'results/geometry_audit/context_vectors.mat',Q3/'results/q2_transfer/q2_transfer_figure_data.mat',Q3/'results/change/change_arrays.npz',Q3/'results/q2_transfer/mosaic_primary.npz']
files.update(required)
# Include only pre-optical frozen-inference NPZ; after-optical stress is retained in tables/manifests.
files.update((Q3/'results/q2_transfer').glob('pre_*_predictions.npz'))
files.update((Q3/'results/q2_transfer').glob('pre_*_patches.npz'))
files.update(p for p in sar_files if p.is_file() and p.suffix.lower()=='.xml')
for item in selected:
    files.update(BASE/r['path'] for r in item['files'] if Path(r['path']).suffix.lower() not in ['.tif','.tiff','.jpg','.png'])
files.update(s2_paths);files.update(scripts);files.add(BASE/'root_review/mux_input_restore_verification.json')
files.add(BASE/'Q3_reproducibility_manifest.json')
assert all(p.is_file() for p in files)
zip_path=BASE/'Q3_Source.zip'
with zipfile.ZipFile(zip_path,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6,allowZip64=True) as z:
    for p in sorted(files):z.write(p,p.relative_to(BASE).as_posix())
    z.writestr('Q3_PACKAGE_CONTENTS.json',json.dumps([record(p) for p in sorted(files)],ensure_ascii=False,indent=2))
with zipfile.ZipFile(zip_path) as z:
    bad=z.testzip();assert bad is None,bad
    names=z.namelist()
    assert not any('/.venv/' in n or '/cache/' in n or '/archive_v1_afteropt/' in n for n in names)
    assert not any(n.startswith('APMCM_Q3_Official/data/sar/') and n.endswith(('.tif','.tiff','.tar.gz')) for n in names)
    assert not any('/q2_transfer/'+prefix in n and n.endswith('.npz') for n in names for prefix in ['cdf_hh_','cdf_hv_','linear_hh_'])
report=dict(zip=record(zip_path),entries=len(names),testzip_passed=True,excluded_raw_archives=True,excluded_afteropt_temporary_npz=True,manifest=record(target))
(BASE/'Q3_Source.zip.sha256').write_text(report['zip']['sha256']+'  Q3_Source.zip\n',encoding='ascii')
(Q3/'docs/package_verification.json').write_text(json.dumps(report,indent=2),encoding='utf8')
print(json.dumps(report,indent=2))
