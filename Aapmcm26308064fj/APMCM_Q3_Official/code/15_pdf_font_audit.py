"""Check PDF compatibility without modifying figures or scientific data."""
from pathlib import Path
import subprocess,json,hashlib,argparse,shutil
import fitz

ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'docs/font_embedding';OUT.mkdir(exist_ok=True)
p=argparse.ArgumentParser();p.add_argument('--capture-before',action='store_true');args=p.parse_args()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def snapshot():
    sizes={}
    for pdf in sorted((ROOT/'figures').glob('Q3_Fig*.pdf')):
        d=fitz.open(pdf);sizes[pdf.name]=list(d[0].rect)
    return dict(pdf_rects_pt=sizes,unchanged_files={p.name:sha(p) for p in sorted((ROOT/'figures').glob('Q3_Fig*')) if p.suffix.lower() in ['.fig','.png','.svg']})
if args.capture_before:
    (OUT/'before.json').write_text(json.dumps(snapshot(),indent=2));print('Captured five PDF sizes and15 frozen non-PDF hashes');raise SystemExit(0)
before=json.loads((OUT/'before.json').read_text());after=snapshot()
assert before['pdf_rects_pt']==after['pdf_rects_pt'],(before['pdf_rects_pt'],after['pdf_rects_pt'])
assert before['unchanged_files']==after['unchanged_files'],'PNG/FIG/SVG changed'
records=[]
for pdf in sorted((ROOT/'figures').glob('Q3_Fig*.pdf')):
    d=fitz.open(pdf);page=d[0]
    spans=[s for b in page.get_text('dict')['blocks'] if 'lines' in b for line in b['lines'] for s in line['spans'] if s['text'].strip()]
    outside=[s['text'] for s in spans if not page.rect.contains(fitz.Rect(s['bbox']))]
    assert not outside,(pdf,outside)
    fonts=subprocess.run([shutil.which('pdffonts'),str(pdf)],capture_output=True,text=True)
    render=subprocess.run([shutil.which('pdftoppm'),'-f','1','-singlefile','-scale-to','1100','-png',str(pdf),str(OUT/pdf.stem)],capture_output=True,text=True)
    (OUT/(pdf.stem+'_fonts.txt')).write_text(fonts.stdout,encoding='utf8')
    assert fonts.returncode==0 and not fonts.stderr,(pdf,fonts.stderr)
    assert render.returncode==0 and not render.stderr,(pdf,render.stderr)
    # Last five pdffonts fields are emb/sub/uni/object/ID; all resources embedded.
    font_lines=[line for line in fonts.stdout.splitlines()[2:] if line.strip()]
    assert font_lines and all(line.split()[-5]=='yes' for line in font_lines),(pdf,fonts.stdout)
    records.append(dict(figure=pdf.name,rect_pt=list(page.rect),size_unchanged=True,non_pdf_files_unchanged=True,text_spans=len(spans),outside_text=[],min_text_pt=min(s['size'] for s in spans),font_count=len(font_lines),all_fonts_embedded=True,pdffonts_stderr=fonts.stderr,pdftoppm_stderr=render.stderr,pdf_sha256=sha(pdf)))
(OUT/'verification.json').write_text(json.dumps(dict(passed=True,figures=records),indent=2))
print(json.dumps(records,indent=2))
main=ROOT/'main.pdf'
fonts=subprocess.run([shutil.which('pdffonts'),str(main)],capture_output=True,text=True)
render=subprocess.run([shutil.which('pdftoppm'),'-f','9','-l','9','-singlefile','-scale-to','900','-png',str(main),str(OUT/'manuscript_page09')],capture_output=True,text=True)
assert fonts.returncode==render.returncode==0 and not fonts.stderr and not render.stderr,(fonts.stderr,render.stderr)
font_lines=[line for line in fonts.stdout.splitlines()[2:] if line.strip()]
assert font_lines and all(line.split()[-5]=='yes' for line in font_lines),fonts.stdout
audit=json.loads((ROOT/'docs/qa/manuscript_text_audit.json').read_text())
assert not any(p['outside_page'] for p in audit['page_audit'])
main_record=dict(passed=True,pages=audit['pages'],all_fonts_embedded=True,pdffonts_stderr=fonts.stderr,pdftoppm_stderr=render.stderr,min_multichar_span_pt=min(p['min_multichar_span_pt'] for p in audit['page_audit']),outside_page=[])
(OUT/'manuscript_verification.json').write_text(json.dumps(main_record,indent=2))
print(json.dumps(main_record,indent=2))
