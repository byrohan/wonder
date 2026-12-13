"""Extend both datasets to cover the end of the aerial search."""
import numpy as np
from fields import ocean,wind,R

DATES=np.arange('2014-03-07','2014-05-01',dtype='datetime64[D]')
BOUNDS=(-40,-12,67,112)


def load():
    for m in ['wind','glob','g12']:
        name='april_'+m
        digest=wind(DATES,name) if m=='wind' else ocean(m,DATES,output=name,bounds=BOUNDS)
        saved=R/(name+'.sha256')
        if saved.exists() and saved.read_text().strip()!=digest: raise ValueError(name+' upstream field changed')
        saved.write_text(digest+'\n')


if __name__=='__main__':load()
