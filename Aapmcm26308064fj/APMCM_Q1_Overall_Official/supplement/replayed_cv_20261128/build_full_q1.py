"""Build/verify a new full-source wrapper without changing original Q1 files."""
import argparse
import hashlib
import json
import re
from pathlib import Path
import fitz


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--phase',choices=['prepare','verify'],required=True)
    a=parser.parse_args();root=Path(__file__).resolve().parent;q1=root.parents[1]
    before=root/'results/FULL_SOURCE_BUILD_BEFORE.json'
    if a.phase=='prepare':
        protected=['main.tex','main.pdf','data/spatial_cv_summary.csv',
                   'python_reference/rf_cooc.joblib','python_reference/rf_base.joblib',
                   'python_reference/reference_rf.joblib']
        snapshot={n:sha(q1/n) for n in protected}
        original=(q1/'main.tex').read_text(encoding='utf-8-sig')
        assert original.count(r'\end{document}')==1
        addition=r'''
\clearpage
\begingroup
\graphicspath{{supplement/replayed_cv_20261128/results/}{figures/matlab_output/}{figures/}}
\renewcommand{\thetable}{S\arabic{table}}
\renewcommand{\thefigure}{S\arabic{figure}}
\setcounter{table}{1}
\setcounter{figure}{1}
\input{supplement/replayed_cv_20261128/sections/replayed_cv.tex}
\endgroup
\end{document}
'''
        wrapper=original.replace(r'\end{document}',addition)
        (q1/'main_with_replay.tex').write_text(wrapper,encoding='utf-8')
        before.write_text(json.dumps(snapshot,indent=2),encoding='utf-8')
    else:
        snapshot=json.loads(before.read_text())
        for n,h in snapshot.items():assert sha(q1/n)==h,n
        target=q1/'Q1_Chapter_With_Replay.pdf';d=fitz.open(target)
        assert len(d)==8
        header_checks=[]
        for i,p in enumerate(d):
            expected=rf'Page\s+{i+1}\s+of\s+8'
            assert re.search(expected,p.get_text()),f'Header mismatch page {i+1}'
            header_checks.append(f'Page {i+1} of 8')
        log=(q1/'main_with_replay.log').read_text(encoding='utf-8',errors='replace')
        assert 'Overfull' not in log
        report=dict(build_mode='Full original LaTeX source plus new supplemental input; no PDF concatenation',
                    protected_original_sha256=snapshot,original_pdf_modified=False,
                    original_pages=len(fitz.open(q1/'main.pdf')),combined_pages=len(d),
                    combined_pdf_sha256=sha(target),header_checks=header_checks,
                    wrapper='main_with_replay.tex',undefined_references='There were undefined references' in log,
                    overfull_warnings=False)
        assert not report['undefined_references']
        (root/'results/APPENDIX_BUILD.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
        d[-1].get_pixmap(matrix=fitz.Matrix(1.3,1.3),alpha=False).save(root/'results/full_source_appendix_preview.png')
        print(json.dumps(report,indent=2))


if __name__=='__main__':main()
