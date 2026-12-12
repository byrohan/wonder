"""Read public Go Phoenix report diagrams. Never redistribute the original images."""
from sources import retrieve
import pymupdf
import numpy as np
URL='https://mh370.radiantphysics.com/wp-content/uploads/2023/10/Contact-Investigation-Report-GP-merged.pdf'
SHA='69afabf4698c292b462bc6b730f0cc84203d17cd0b1b7ea048bf2abadf8422df'
def report():
    return retrieve(URL,'gp_report.pdf',SHA,size_limit=80_000_000)

def panel(pdf,k):
    p=pdf[k-1]
    v=[a[0] for a in p.get_images() if a[2:4]==(800,600)]
    assert len(v)==1
    image=pymupdf.Pixmap(pdf,v[0])
    assert image.n==3
    return np.frombuffer(image.samples,np.uint8).reshape(600,800,3).astype(int)

def render():
    """Optional high-level line inventory for Vision on macOS."""
    from pathlib import Path
    root=Path('data/ocr')
    root.mkdir(exist_ok=True,parents=True)
    with pymupdf.open(report()) as d:
        for i,p in enumerate(d):
            f=root/f'p{i+1:03}.png'
            if not f.exists():
                p.get_pixmap(matrix=pymupdf.Matrix(2.5,2.5),
                         clip=pymupdf.Rect(0,75,p.rect.width,400)).save(str(f))

if __name__=='__main__':
    render()
