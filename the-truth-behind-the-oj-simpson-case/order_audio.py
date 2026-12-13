"""Small unprompted comparisons around the Bronco exchange.
Returns flags only. Verify against the actual recording by ear.
"""
import argparse,json,re
from pathlib import Path
from itertools import product
from collections import Counter
from listen import materialize,ROOT,RATE

# Each setting contains the question, responses through 'phone' and the
# trailing comment. No word timestamps, previous context, prompt, or edits.
GRID=list(product([786,787,788,790,791],[810,813,815]))
PATTERNS={
 'bleeding':r'\bbleeding\b',
 # Two exploratory checks added after inspecting the decodes. Report both.
 'believing_at_my_house':r'\bbelieving at my house\b',
 'house_then_vehicle':r'\bhouse\b.{0,11}\bthen\b.{0,65}\bbroncos?\b',
 'house':r'\b(?:my|the) house\b',
 'order':r'\bbleeding\b.{0,32}\bhouse\b.{0,11}\bthen\b.{0,65}\bbronco\b',
 'phone_from_vehicle':r'\bphone out of (?:my|the) bronco\b',
 'whatever':r'\bwhatever that is\b',
 'case_or_supplies':r'\b(?:case|casing|stuff|package|battery|batteries|charger|accessories|attachments)\b',
 'bag':r'\bbag\b'}

def flags(s):
    norm=' '.join(re.sub('[^a-z ]',' ',s.lower()).split())
    return [k for k,p in PATTERNS.items() if re.search(p,norm)]

def run(name,offline,trace):
    import imageio_ffmpeg as ff
    import numpy as np
    import subprocess
    from faster_whisper import WhisperModel
    materialize(json.loads(Path('audio-sources.json').read_text()),[name],offline)
    cmd=[ff.get_ffmpeg_exe(),'-loglevel','error','-i',str(ROOT/'public-interview.wmv'),
         '-t','816','-vn','-ac','1','-ar',str(RATE),'-f','s16le','-']
    pcm=np.frombuffer(subprocess.check_output(cmd),dtype='<i2').astype('float32')/32768
    model=WhisperModel(str(ROOT/'models'/name),device='cpu',compute_type='int8',
                       cpu_threads=2,local_files_only=True)
    out=[]
    for a,b in GRID:
        segments,_=model.transcribe(pcm[a*RATE:b*RATE],language='en',task='transcribe',
            beam_size=5,temperature=0,condition_on_previous_text=False,
            initial_prompt=None,vad_filter=False,without_timestamps=True)
        text=' '.join(s.text for s in segments)
        if trace:
            print(name,a,b,text,file=trace,flush=True)
        out.append([a,b,flags(text)])
    totals=Counter(k for a,b,keys in out for k in keys)
    return dict(windows=out,counts={k:totals[k] for k in PATTERNS})

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--offline',action='store_true')
    p.add_argument('--trace',action='store_true')
    args=p.parse_args()
    ROOT.mkdir(exist_ok=True,parents=True)
    trace=(ROOT/'orders.trace').open('w') if args.trace else None
    results={name:run(name,args.offline,trace) for name in ('medium.en','large-v3')}
    if trace:trace.close()
    print(json.dumps(results,indent=2,sort_keys=True))
