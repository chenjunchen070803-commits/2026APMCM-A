"""Create a separate Q1 chapter with the two new evidence supplements."""
from pathlib import Path
import argparse,hashlib,json,re
import fitz

Q1=Path(__file__).resolve().parents[1]
OUT=Q1/'docs/FINAL_Q1_BUILD.json'
SNAPSHOT=Q1/'docs/FINAL_Q1_PROTECTED_BEFORE.json'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 p=argparse.ArgumentParser();p.add_argument('phase',choices=['prepare','verify']);a=p.parse_args()
 if a.phase=='prepare':
  names=['main.tex','main.pdf','data/spatial_cv_summary.csv',
    'python_reference/rf_cooc.joblib','python_reference/rf_base.joblib','python_reference/reference_rf.joblib',
    'main_with_replay.tex','Q1_Chapter_With_Replay.pdf']
  before={name:sha(Q1/name) for name in names}
  original=(Q1/'main.tex').read_text(encoding='utf-8-sig')
  reference=(Q1/'supplement/reference_landcover_20261128/references.tex').read_text(encoding='utf8')
  assert original.count(r'\end{thebibliography}')==1
  text=original.replace(r'\end{thebibliography}',reference+'\n'+r'\end{thebibliography}')
  addition=r'''
\clearpage
\begingroup
\graphicspath{{supplement/replayed_cv_20261128/results/}{supplement/reference_landcover_20261128/results/}{figures/matlab_output/}{figures/}}
\renewcommand{\thetable}{S\arabic{table}}
\renewcommand{\thefigure}{S\arabic{figure}}
\setcounter{table}{1}
\setcounter{figure}{1}
\input{supplement/replayed_cv_20261128/sections/replayed_cv.tex}
\clearpage
\input{supplement/reference_landcover_20261128/sections/reference_landcover.tex}
\endgroup
\end{document}
'''
  assert text.count(r'\end{document}')==1
  (Q1/'main_with_supplements.tex').write_text(text.replace(r'\end{document}',addition),encoding='utf8')
  SNAPSHOT.write_text(json.dumps(before,indent=2),encoding='utf8')
 else:
  before=json.loads(SNAPSHOT.read_text())
  assert all(sha(Q1/name)==h for name,h in before.items()),'An original Q1 file changed.'
  pdf=Q1/'Q1_Chapter_Final.pdf';d=fitz.open(pdf);headers=[];outside=[]
  for i,page in enumerate(d):
   header=re.search(r'Page\s+(\d+)\s+of\s+(\d+)',page.get_text())
   assert header and (int(header[1]),int(header[2]))==(i+1,len(d)),i+1
   headers.append(header.group(0))
   for b in page.get_text('dict')['blocks']:
    for line in b.get('lines',[]):
     for s in line['spans']:
      x0,y0,x1,y1=s['bbox']
      if s['text'].strip() and (x0<0 or y0<0 or x1>page.rect.width or y1>page.rect.height):outside.append(dict(page=i+1,text=s['text'],bbox=s['bbox']))
  assert not outside,outside
  log=(Q1/'main_with_supplements.log').read_text(errors='replace')
  assert 'Overfull' not in log and 'undefined references' not in log and 'undefined citations' not in log
  report=dict(passed=True,pages=len(d),pdf_sha256=sha(pdf),original_files_unchanged=True,
    protected_sha256=before,header_checks=headers,text_outside_page=outside,
    contents=['Original six-page question body and spatial-transfer supplement','New replayable spatial CV','2021 reference-land-cover error association'])
  OUT.write_text(json.dumps(report,indent=2),encoding='utf8');print(json.dumps(report,indent=2),flush=True)
if __name__=='__main__':main()
