"""No-prompt transcription sensitivity test for one public interview passage.

Use with the versions in audio-requirements.txt. Never uploads anything.
No full text or audio in the output. Relative time in the specified copy.
"""
from __future__ import annotations
import argparse, hashlib, json, os, re, subprocess
from pathlib import Path
from collections import Counter
from itertools import product

ROOT = Path(os.environ.get('LISTEN_CACHE', '.cache'))
RATE = 16000
WINDOWS = list(product([669, 673, 675, 677], [687, 691, 696]))
# In the given decode, the first "message" is around 681 and the
# contested phrase following "my message(s)" is around 683.
MASKS = {'unaltered': None, 'mute_late': (682.68, 683.92),
         'mute_early': (680.36, 681.68)}

def mark(text):
    s = ' '.join(re.sub('[^a-z ]', ' ', text.lower()).split())
    # Count literal matches only, report both if they coexist, allow
    # repetitions. Require the second clause to be after a check verb.
    suffix = re.split(r'\bcheck(?:ed|ing)?\b', s, maxsplit=1)
    first = suffix[0]
    after = suffix[1] if len(suffix) == 2 else ''
    patterns = {
        'first_she_left': (first, r'\bshe (?:(?:had|d|has) )?left (?:me )?(?:a )?messages?\b'),
        'first_i_left': (first, r'\bi (?:had )?left (?:her )?(?:a )?messages?\b'),
        'late_she_left_me': (after, r'\bshe (?:(?:had|d|has) )?left me (?:a )?messages?\b'),
        'late_left_me': (after, r'\bleft me (?:a )?messages?\b'),
        # Exploratory broader match introduced after seeing the first
        # large-model hypothesis omit the indirect object.
        'late_she_left_optional_me': (after, r'\bshe (?:(?:had|d|has) )?left (?:me )?(?:a )?messages?\b'),
        'late_no_new': (after, r'\bno new messages?\b'),
        'called_her': (s, r'\bcalled her\b'),
        'couple_times': (s, r'\bcouple (?:of )?times\b'),
        'checked_my': (s, r'\bchecked my messages?\b'),
        'leave_town': (s, r'\bleave town\b'),
        'came_back': (s, r'\bcame back\b')
    }
    return [key for key, (part, regex) in patterns.items() if re.search(regex, part)]

def digest(file):
    h = hashlib.sha256()
    with file.open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()

def decoded():
    import imageio_ffmpeg as ff
    import numpy as np
    cmd = [ff.get_ffmpeg_exe(), '-loglevel', 'error', '-i', str(ROOT/'public-interview.wmv'),
           '-t', '700', '-vn', '-ac', '1', '-ar', str(RATE), '-f', 's16le', '-']
    pcm = np.frombuffer(subprocess.check_output(cmd), dtype='<i2')
    if len(pcm) < RATE*696:
        raise ValueError('Truncated decode')
    return pcm.astype('float32') / 32768

def variants(audio):
    for start, stop in WINDOWS:
        for key, mute in MASKS.items():
            clip = audio[start*RATE:stop*RATE].copy()
            if mute:
                a, b = [round((t-start)*RATE) for t in mute]
                clip[a:b] = 0
            yield start, stop, key, clip

def transcribe(modelname, audio, trace=None):
    from faster_whisper import WhisperModel
    model = WhisperModel(str(ROOT/'models'/modelname), device='cpu',
                         compute_type='int8', cpu_threads=2, local_files_only=True)
    rows = []
    for a, b, key, clip in variants(audio):
        segments, _ = model.transcribe(clip, language='en', task='transcribe',
                beam_size=5, temperature=0, condition_on_previous_text=False,
                initial_prompt=None, vad_filter=False, without_timestamps=True)
        text = ' '.join(seg.text for seg in segments)
        if trace is not None:
            print(modelname, a, b, key, text, file=trace, flush=True)
        rows.append(dict(start=a, stop=b, variant=key, hits=mark(text)))
    return rows

def counts(rows):
    out = {}
    for key in MASKS:
        group = [x for x in rows if x['variant']==key]
        out[key] = dict(n=len(group), hits=Counter(t for x in group for t in x['hits']))
    return out

def materialize(manifest, names, offline=False):
    for name, row in manifest.items():
        if name != 'public-interview.wmv' and name.split('/')[1] not in names:
            continue
        path = ROOT / name
        if not path.is_file():
            if offline:
                raise FileNotFoundError(path)
            path.parent.mkdir(exist_ok=True, parents=True)
            partial = path.with_suffix('.partial')
            subprocess.run(['curl','--proto','=https','--proto-redir','=https',
                '-fsSL','--max-filesize',str(row['bytes']), '--connect-timeout','30',
                '--max-time','1800','--limit-rate','15M','-o',str(partial), row['url']], check=True)
            if digest(partial) != row['sha256']:
                raise ValueError(f'Different bytes from public source for {name}. Review before use.')
            partial.replace(path)
        elif path.stat().st_size != row['bytes'] or digest(path) != row['sha256']:
            raise ValueError(f'Mismatch for {name}')

def pilot(audio, trace=None):
    """Same four windows as the exploratory greedy CTC baseline."""
    from itertools import groupby
    import numpy as np
    import onnxruntime as ort
    opts = ort.SessionOptions()
    opts.intra_op_num_threads = 2
    opts.inter_op_num_threads = 1
    sess = ort.InferenceSession(str(ROOT/'models/model.onnx'),sess_options=opts,
                                providers=['CPUExecutionProvider'])
    chars = {j:i for i,j in json.loads((ROOT/'models/vocab.json').read_text()).items()}
    out = []
    for start, stop in [(672,692),(678,686),(680,685),(660,696)]:
        x = audio[start*RATE:stop*RATE].copy()
        x = (x-x.mean())/np.sqrt(x.var()+1e-7)
        scores = sess.run(None,{sess.get_inputs()[0].name:x[None]})[0][0]
        text = ''.join(chars[k] for k,_ in groupby(scores.argmax(-1)) if k).replace('|',' ')
        if trace is not None:
            print('ctc',start,stop,text,file=trace,flush=True)
        out.append(dict(start=start,stop=stop,hits=mark(text)))
    return out

def main():
    import sys
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--offline',action='store_true')
    p.add_argument('--trace',action='store_true',help='Print local hypotheses to stderr')
    p.add_argument('--models',nargs='+',choices=['ctc','medium.en','large-v3'],
                   default=['ctc','medium.en','large-v3'])
    args = p.parse_args()
    needed = set(args.models)
    if 'ctc' in needed:
        needed.update(['model.onnx','vocab.json'])
    materialize(json.loads(Path('audio-sources.json').read_text()),needed,args.offline)
    trace = sys.stderr if args.trace else None
    audio = decoded()
    out = {}
    for name in args.models:
        if name == 'ctc':
            out[name] = pilot(audio, trace)
        else:
            rows = transcribe(name,audio,trace)
            out[name] = dict(rows=rows,counts=counts(rows))
    print(json.dumps(out,sort_keys=True,indent=2))

if __name__ == '__main__':
    main()
