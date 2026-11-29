"""Render final manuscript and audit vector text sizes/bounds (no data drawing)."""
from pathlib import Path
import json
import fitz

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'docs/qa';OUT.mkdir(exist_ok=True)
doc=fitz.open(ROOT/'main.pdf')
pages=[]
for i,page in enumerate(doc):
    page.get_pixmap(matrix=fitz.Matrix(1.25,1.25),alpha=False).save(OUT/f'page{i+1:02d}.png')
    spans=[s for b in page.get_text('dict')['blocks'] if 'lines' in b for line in b['lines'] for s in line['spans'] if s['text'].strip()]
    ordinary=[s for s in spans if len(s['text'].strip())>1]
    outside=[s['text'] for s in spans if not page.rect.contains(fitz.Rect(s['bbox']))]
    pages.append(dict(page=i+1,min_span_pt=min(s['size'] for s in spans),min_multichar_span_pt=min(s['size'] for s in ordinary),outside_page=outside))
record=dict(pages=len(doc),page_audit=pages,note='Short mathematical exponents may be smaller than ordinary labels. Page rendering requires visual inspection.')
(OUT/'manuscript_text_audit.json').write_text(json.dumps(record,indent=2))
figures=[]
for p in sorted((ROOT/'figures').glob('Q3_Fig*.pdf')):
    fig=fitz.open(p);pg=fig[0]
    spans=[s for b in pg.get_text('dict')['blocks'] if 'lines' in b for line in b['lines'] for s in line['spans'] if s['text'].strip()]
    figures.append(dict(figure=p.name,width_mm=pg.rect.width*25.4/72,height_mm=pg.rect.height*25.4/72,min_text_pt=min(s['size'] for s in spans),inserted_scale=146.4/(pg.rect.width*25.4/72),outside_page=[s['text'] for s in spans if not pg.rect.contains(fitz.Rect(s['bbox']))]))
(OUT/'figure_pdf_text_audit.json').write_text(json.dumps(figures,indent=2))
print(json.dumps(record,indent=2));print(json.dumps(figures,indent=2))
