"""Optional second local OCR. Writes private text under the cache, never to Git.

With source PDFs present, run after installing the packages in ocr-requirements.txt.
Use --part 02 --pages 589:591 for a small example. Review the image, not just OCR.
"""
import argparse, os, time
from vault import ROOT, SOURCES, checksum, verify_files
from pathlib import Path
from urllib.request import urlopen
os.environ.setdefault('OMP_THREAD_LIMIT','1')

ENGLISH='https://raw.githubusercontent.com/tesseract-ocr/tessdata_best/4.1.0/eng.traineddata'
DIGEST='8280aed0782fe27257a68ea10fe7ef324ca0f8d85bd2fd145d1c2b560bcb66ba'

def language(folder):
    folder.mkdir(parents=True,exist_ok=True)
    data=folder/'eng.traineddata'
    if not data.is_file():
        with urlopen(ENGLISH,timeout=80) as reply:
            data.write_bytes(reply.read(30000000))
    if checksum(data)!=DIGEST:
        raise ValueError('English model mismatch')

def priority(k,i):
    spans={'01':[(39,53),(425,475)], '02':[(386,475),(500,600)],
           '03':[(37,62),(90,106),(170,204)], '08':[(78,107)]}
    return not any(a<=i<=b for a,b in spans.get(k,[]))

def scan(parts, output, data, bounds=None):
    import pypdfium2 as pdf
    from tesserocr import PyTessBaseAPI
    if any(s!='verified' for s in verify_files(parts).values()):
        raise RuntimeError('Fetch the requested parts first using vault.py')
    language(data)
    with PyTessBaseAPI(path=str(data),lang='eng') as api:
        for step in (False,True):
            for k in parts:
                folder=output/k
                folder.mkdir(parents=True,exist_ok=True)
                with pdf.PdfDocument(ROOT/(k+'.pdf')) as doc:
                    assert len(doc)==SOURCES[k]['pages']
                    for index in range(len(doc)):
                        i=index+1
                        if bounds and not bounds[0]<=i<=bounds[1]:continue
                        if priority(k,i)!=step:continue
                        target=folder/f'{i:04d}.txt'
                        if target.is_file():continue
                        page=doc[index]
                        scale=min(3.0,2600/max(page.get_size()))
                        bitmap=page.render(scale=scale,grayscale=True)
                        api.SetImage(bitmap.to_pil())
                        raw=api.GetUTF8Text()
                        bitmap.close()
                        page.close()
                        api.Clear()
                        tmp=target.with_suffix('.tmp')
                        tmp.write_text(raw)
                        tmp.replace(target)
                        print(time.strftime('%H:%M:%S'), k, i, len(raw),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--part',choices=list(SOURCES),nargs='+',default='02 03 01 08 05 04 07 06 09'.split())
    p.add_argument('--pages',help='One-based inclusive range, e.g. 589:591')
    p.add_argument('--out',default='.cache',type=Path)
    args=p.parse_args()
    scan(args.part,args.out/'ocr2',args.out/'tessdata',
         tuple(map(int,args.pages.split(':'))) if args.pages else None)
