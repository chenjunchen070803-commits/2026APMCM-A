"""Render all standalone pages and inspect full-canvas MATLAB PDF text bounds."""
from pathlib import Path
import argparse,json,hashlib
import fitz
from PIL import Image,ImageDraw
def run(root):
 root=Path(root).resolve();doc=fitz.open(root/'main.pdf');out=root/'docs/rendered';out.mkdir(exist_ok=True);thumb=[];pages=[]
 for old in out.glob('page*.png'):
  if old.stem[4:].isdigit() and int(old.stem[4:])>len(doc):
   assert old.resolve().is_relative_to(out.resolve());old.unlink()
 for n,page in enumerate(doc):
  page.get_pixmap(matrix=fitz.Matrix(1.5,1.5),alpha=False).save(out/f'page{n+1:02}.png');im=Image.open(out/f'page{n+1:02}.png');im.thumbnail((400,570));c=Image.new('RGB',(420,600),'#eeeeee');c.paste(im,((420-im.width)//2,22));ImageDraw.Draw(c).text((10,4),f'{root.name} page {n+1}',fill='black');thumb.append(c)
  spans=[s for b in page.get_text('dict')['blocks']if'lines'in b for l in b['lines']for s in l['spans']if s['text'].strip()];pages.append(dict(page=n+1,words=len(page.get_text().split()),outside_page=[s['text']for s in spans if s['bbox'][0]<-.5 or s['bbox'][2]>page.rect.width+.5],text=page.get_text()))
 sheet=Image.new('RGB',(1260,600*((len(thumb)+2)//3)),'white')
 for k,c in enumerate(thumb):sheet.paste(c,((k%3)*420,(k//3)*600))
 sheet.save(root/'docs/contact_sheet.png');figures=[]
 for path in (root/'figures/matlab_output').glob('*.pdf'):
  page=fitz.open(path)[0];spans=[s for b in page.get_text('dict')['blocks']if'lines'in b for l in b['lines']for s in l['spans']if s['text'].strip()];figures.append(dict(file=path.name,width_mm=page.rect.width/72*25.4,height_mm=page.rect.height/72*25.4,min_font_pt=min(s['size']for s in spans),outside_text=[s['text']for s in spans if s['bbox'][0]<-.5 or s['bbox'][1]<-.5 or s['bbox'][2]>page.rect.width+.5 or s['bbox'][3]>page.rect.height+.5]))
 audit=dict(pages=pages,figures=figures,main_sha256=hashlib.sha256((root/'main.pdf').read_bytes()).hexdigest());(root/'docs/pdf_audit.json').write_text(json.dumps(audit,indent=2),encoding='utf8');assert all(not p['outside_page']for p in pages)and all(not f['outside_text']for f in figures);print(root.name,len(pages),'pages; all text within full canvas')
if __name__=='__main__':p=argparse.ArgumentParser();p.add_argument('root');run(p.parse_args().root)
