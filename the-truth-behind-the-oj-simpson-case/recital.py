"""Can we hear a change of subject before the closet answer?

The two complete-file decodes motivated the test. The clips overlap and
share one source. The interventions use approximate times from these decodes.
There is no inference about speakers from the recognizer.
"""
import json,re,sys,time,subprocess,argparse
from itertools import product
from collections import Counter
from pathlib import Path
from listen import materialize,ROOT,RATE
from archive import excerpt
from evidence import verify

MASKS={'none':None,'mute_question':(1083.89,1086.72),
       'mute_answer':(1086.72,1098.28),'mute_exchange':(1083.89,1098.28)}
GRID=list(product([1076,1078,1080],[1104,1106]))
CITES=[
 ('oj-stmnt',647,669,'black pants','Bugle Boy','hanging in my closet'),
 ('oj-stmnt',671,677,'bathroom','golf'),
 ('oj_depo2',10608,10658,'wore to the recital','Hung them up','golf pants'),
 ('oj_depo4',1727,1739,'black pants','blue pants','bathroom','recital'),
 ('oj_depo4',1787,1793,'Golf pants',"McDonald"),
 ('oj_depo8',6387,6398,'bathroom','hang them up? A: No','detectives','A: No'),
 ('oj_depo8',6410,6427,'pants that I wore last night','across the tub'),
 ('jan13-97',617,635,'Bugle Boy','across my tub','closet'),
 ('rk_depo1',4615,4623,'bathroom','hamper'),
 ('rk_depo1',4675,4701,'dark pants',"wasn't real close",'bathtub')
]
def flags(s):
    s=' '.join(re.sub('[^a-z ]',' ',s.lower()).split())
    pats={'recital':r'\brecital\b','question':r'\bwhat you wore to (?:the )?recital\b',
        'white_shirt':r'\bwhite (?:t |tee )?shirt\b',
        'sequence':r'\brecital\b.{0,50}\bno\b.{0,140}\bwhite (?:t |tee )?shirt\b',
        'slacks':r'\bslacks\b','flats':r'\bflats\b','closet':r'\bcloset\b',
        'brand':r'\bbugle boy[s]?\b'}
    return [k for k,p in pats.items() if re.search(p,s)]

def test_audio(name,offline,trace):
    import numpy as np
    import imageio_ffmpeg as ff
    from faster_whisper import WhisperModel
    materialize(json.loads(Path('audio-sources.json').read_text()),[name],offline)
    cmd=[ff.get_ffmpeg_exe(),'-loglevel','error','-i',str(ROOT/'public-interview.wmv'),
         '-t','1107','-vn','-ac','1','-ar',str(RATE),'-f','s16le','-']
    pcm=np.frombuffer(subprocess.check_output(cmd),dtype='<i2').astype('float32')/32768
    model=WhisperModel(str(ROOT/'models'/name),device='cpu',compute_type='int8',
                       cpu_threads=2,local_files_only=True)
    groups={}
    for mode,mask in MASKS.items():
        rows=[]
        for a,b in GRID:
            part=pcm[a*RATE:b*RATE].copy()
            if mask:
                i,j=[round((t-a)*RATE) for t in mask]
                part[i:j]=0
            segments,_=model.transcribe(part,language='en',task='transcribe',
                beam_size=5,temperature=0,condition_on_previous_text=False,
                initial_prompt=None,vad_filter=False,without_timestamps=True)
            s=' '.join(seg.text for seg in segments)
            if trace:print(name,a,b,mode,s,file=trace,flush=True)
            print(time.strftime('%H:%M:%S'),name,a,b,mode,file=sys.stderr,flush=True)
            rows.append([a,b,flags(s)])
        groups[mode]=dict(rows=rows,totals=dict(Counter(k for a,b,keys in rows for k in keys)))
    return groups

def audit():
    return dict(citations=verify(CITES),transcript_flags=flags(excerpt('oj-stmnt',647,677)),
                elapsed_seconds_approx=list(MASKS['mute_exchange']))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--audio',action='store_true')
    p.add_argument('--offline',action='store_true')
    p.add_argument('--trace',action='store_true')
    args=p.parse_args()
    out=audit()
    if args.audio:
        ROOT.mkdir(parents=True,exist_ok=True)
        trace=(ROOT/'recital.trace').open('w') if args.trace else None
        for name in ('medium.en','large-v3'):
            out[name]=test_audio(name,args.offline,trace)
        if trace:trace.close()
    print(json.dumps(out,indent=2,sort_keys=True))
