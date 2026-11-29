"""Append the new compiled page, preserving the original Q1 PDF byte-for-byte."""
import hashlib
import json
from pathlib import Path
import fitz


def main():
    root=Path(__file__).resolve().parent
    q1=root.parents[1]
    original=q1/'main.pdf'; appendix=root/'appendix_main.pdf'
    before=hashlib.sha256(original.read_bytes()).hexdigest()
    source=fitz.open(original); extra=fitz.open(appendix)
    assert len(source)==7 and len(extra)==1, 'Expected original 7 pages + one new page'
    result=fitz.open(); result.insert_pdf(source); result.insert_pdf(extra)
    target=q1/'Q1_Chapter_With_Replay.pdf'
    result.save(target,garbage=3,deflate=True)
    assert hashlib.sha256(original.read_bytes()).hexdigest()==before
    report=dict(original_pdf_sha256=before,original_pages=len(source),new_appendix_pages=len(extra),
                combined_pages=len(result),combined_pdf_sha256=hashlib.sha256(target.read_bytes()).hexdigest(),
                original_pdf_modified=False)
    (root/'results/APPENDIX_BUILD.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
