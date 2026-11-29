"""Read-only source archives; safe extraction into isolated Q3 data directory."""
from pathlib import Path
import zipfile,tarfile,json,time
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'data'/'sar'; OUT.mkdir(parents=True,exist_ok=True)
archive=next(ROOT.parent.glob('*GF3B_after.zip'))
log=[]
with zipfile.ZipFile(archive) as z:
    for m in z.infolist():
        if m.is_dir():continue
        target=OUT/Path(m.filename).name
        assert target.resolve().is_relative_to(OUT.resolve())
        log.append(dict(zip_member=m.filename,size=m.file_size,extracted=str(target)))
        if not target.exists() or target.stat().st_size!=m.file_size:
            print('EXTRACT_ZIP',target.name,flush=True)
            with z.open(m) as src,target.open('wb') as dst:
                import shutil;shutil.copyfileobj(src,dst,16*1024*1024)
        if target.name.endswith(('.tar.gz','.tgz','.tar')):
            products=OUT/'product';products.mkdir(exist_ok=True)
            with tarfile.open(target,'r:*') as tf:
                for member in tf:
                    path=(products/member.name).resolve()
                    assert path.is_relative_to(products.resolve()),member.name
                    assert not member.issym() and not member.islnk(),member.name
                    log.append(dict(tar_member=member.name,size=member.size,extracted=str(path)))
                    if member.isdir():path.mkdir(parents=True,exist_ok=True);continue
                    assert member.isfile(),member.name
                    if path.exists() and path.stat().st_size==member.size:continue
                    path.parent.mkdir(parents=True,exist_ok=True)
                    print('EXTRACT_TAR',member.name,member.size,flush=True)
                    with tf.extractfile(member) as src,path.open('wb') as dst:shutil.copyfileobj(src,dst,16*1024*1024)
                    (ROOT/'results/intake/extraction_progress.json').write_text(json.dumps(log,ensure_ascii=True,indent=2))
(ROOT/'results/intake/extracted_members.json').write_text(json.dumps(log,ensure_ascii=True,indent=2))
print('EXTRACTION_COMPLETE',flush=True)
