"""Local unprompted word timing on the complete public interview copy.
Use --decode once. Keep transcripts private in LISTEN_CACHE.
"""
import argparse,json,re,subprocess,time,sys
from pathlib import Path
from listen import ROOT,materialize,RATE

def timed(name,offline):
    import numpy as np
    import imageio_ffmpeg as ff
    from faster_whisper import WhisperModel
    materialize(json.loads(Path('audio-sources.json').read_text()),[name],offline)
    cmd=[ff.get_ffmpeg_exe(),'-loglevel','error','-i',str(ROOT/'public-interview.wmv'),
         '-vn','-ac','1','-ar',str(RATE),'-f','s16le','-']
    pcm=np.frombuffer(subprocess.check_output(cmd),dtype='<i2').astype('float32')/32768
    model=WhisperModel(str(ROOT/'models'/name),device='cpu',
                       compute_type='int8',cpu_threads=2,local_files_only=True)
    segments,_=model.transcribe(pcm,language='en',task='transcribe',
            beam_size=5,temperature=0,condition_on_previous_text=False,
            initial_prompt=None,vad_filter=False,word_timestamps=True)
    path=ROOT/(name+'-interview.jsonl')
    with path.with_suffix('.partial').open('w') as out:
        for seg in segments:
            for w in seg.words:
                print(json.dumps([w.start,w.end,w.word]),file=out)
            out.flush()
            print(time.strftime('%H:%M:%S'),name,seg.end,file=sys.stderr,flush=True)
    path.with_suffix('.partial').replace(path)

# Expose selected search landmarks, never a whole interview.
WINDOWS = [(785,815), (820,852), (1075,1111), (1170,1200), (1660,1700)]
TERMS = set("believing bleeding phone bronco house then blood whatever recital pants shirt kitchen napkin closet".split())

def landmarks(model):
    from align import decoded
    words=decoded(model)
    return [dict(window=[lo,hi],token_count=sum(lo<=x<hi for x,_,_ in words),
                 landmarks=[[x,t] for x,_,t in words if lo<=x<hi and t in TERMS])
            for lo,hi in WINDOWS]

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--decode',action='store_true')
    parser.add_argument('--offline',action='store_true')
    args=parser.parse_args()
    for name in ('medium.en','large-v3'):
        if args.decode:timed(name,args.offline)
    print(json.dumps({m:landmarks(m) for m in ('medium.en','large-v3')},indent=2))
