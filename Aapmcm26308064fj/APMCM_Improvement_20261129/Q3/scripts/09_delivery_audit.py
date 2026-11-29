"""Final local delivery checks; never rewrites official files or human review fields."""
from pathlib import Path
import json,hashlib
from datetime import datetime,timezone
import pandas as pd,rasterio as rio,fitz
ROOT=Path(__file__).resolve().parents[1];BASE=ROOT.parents[1];OUT=ROOT/'results'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
cp=BASE/'APMCM_Q3_Official/results/final/primary_core.tif';expected='0a6576adad473012c425de088141a93c74848828a880b5df439b4f256828b4ad'
assert sha(cp)==expected
form=pd.read_csv(ROOT/'human_review/blind_review_blank.csv',keep_default_na=False)
fields=['water_at_center','visibility','geometric_ambiguity','confidence','reviewer','reviewed_at','notes']
assert all((form[k]=='').all() for k in fields);assert len(form)==120
with rio.open(cp) as d:assert d.read(1).sum()==3055
pdfs=[]
for p in [ROOT/'human_review/blind_review_atlas.pdf']+sorted((ROOT/'published').glob('*_extent_overlay.pdf')):
    doc=fitz.open(p);bad=[];sizes=[];fonts=[]
    for i,page in enumerate(doc):
        for b in page.get_text('dict')['blocks']:
            for line in b.get('lines',[]):
                for s in line['spans']:
                    sizes.append(s['size']);rect=fitz.Rect(s['bbox'])
                    if rect.x0<-.5 or rect.y0<-.5 or rect.x1>page.rect.width+.5 or rect.y1>page.rect.height+.5:bad.append(dict(page=i+1,text=s['text'],bbox=list(rect)))
        fonts.extend([dict(name=f[3],extension=f[1]) for f in page.get_fonts()])
    pdfs.append(dict(path=str(p),pages=len(doc),size_mm=[doc[0].rect.width*25.4/72,doc[0].rect.height*25.4/72],minimum_vector_font_pt=min(sizes) if sizes else None,text_out_of_bounds=bad,fonts=fonts))
    assert not bad,(p,bad)
qa=pd.read_csv(OUT/'new_qa_support.csv')
for key in ['landsat_jul09','s2_jul08']:
    r=qa[qa.key==key].iloc[0];assert r.clear_core_km2==0 and pd.isna(r.water_fraction_of_clear_core)
assets=[]
for p in sorted((ROOT/'downloads').rglob('*.tif')):
    with rio.open(p) as d:assets.append(dict(path=str(p.relative_to(ROOT)),sha256=sha(p),bytes=p.stat().st_size,crs=str(d.crs),transform=list(d.transform),shape=list(d.shape),dtype=d.dtypes[0],resolution=list(d.res)))
record=dict(created_utc=datetime.now(timezone.utc).isoformat(),official_core_sha256=sha(cp),official_core_unchanged=True,core_area_km2=1.222,blank_review_rows=120,human_review_status='none completed',qa_zero_denominators_are_NA=True,downloaded_native_assets=assets,pdfs=pdfs,visual_checks=dict(atlas='six PNG pages inspected; model strata hidden; source dates/crosshairs/clouds retained; NoData at center explicitly marked',publication_overlays='three PNGs inspected; contours clipped to printed panels; only internal extent/qualitative diagnostics; not inserted in appendix'),validation_claim='No contemporaneous independent flood labels or independently measured absolute georegistration. No local accuracy claimed.')
(OUT/'delivery_audit.json').write_text(json.dumps(record,indent=2))
files=[]
for p in sorted(ROOT.rglob('*')):
    if not p.is_file() or p.name=='reproducibility_manifest.json' or '__pycache__' in p.parts:continue
    files.append(dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)))
(ROOT/'reproducibility_manifest.json').write_text(json.dumps(dict(created_utc=record['created_utc'],official_core_sha256=sha(cp),files=files),indent=2))
print('DELIVERY_AUDIT_PASSED',len(files),'files',len(assets),'native crops',sum(x['pages'] for x in pdfs),'PDF pages; human fields blank; core unchanged')
print([(p['path'],p['minimum_vector_font_pt']) for p in pdfs])
