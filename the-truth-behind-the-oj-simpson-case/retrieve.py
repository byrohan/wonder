"""Optional local review queue for parallel sworn Q/A excerpts.
Semantic neighbors and NLI ranks are search aids, never evidence.
"""
import argparse, json, os, time, sys, subprocess
from pathlib import Path
from sworn import inventory, usable
from vault import checksum
os.environ.setdefault('TOKENIZERS_PARALLELISM','false')
import numpy as np
import onnxruntime as ort
from tokenizers import Tokenizer

MODELS=Path(os.getenv('QA_MODELS','.cache/models'))

def model(name,download=False,threads=2):
    cfg=json.loads(Path('qa-models.json').read_text())[name]
    folder=MODELS/name
    folder.mkdir(parents=True,exist_ok=True)
    for remote,(size,digest) in cfg['files'].items():
        p=folder/Path(remote).name
        if download and not p.is_file():
            url='https://huggingface.co/'+cfg['repo']+'/resolve/'+cfg['ref']+'/'+remote
            tmp=p.with_suffix('.part')
            subprocess.run(['curl','-fsSL','--proto','=https','--max-filesize',str(size),
                            '--limit-rate','10M','--max-time','950','-o',str(tmp),url],check=True)
            if checksum(tmp)!=digest:raise RuntimeError('Download changed')
            tmp.replace(p)
        if not p.is_file() or checksum(p)!=digest:raise RuntimeError('Missing or changed '+str(p))
    tok=Tokenizer.from_file(str(folder/'tokenizer.json'))
    tok.enable_truncation(max_length=256)
    tok.enable_padding(pad_id=tok.token_to_id('[PAD]'),pad_token='[PAD]')
    options=ort.SessionOptions()
    options.intra_op_num_threads=threads
    options.inter_op_num_threads=1
    options.add_session_config_entry('session.intra_op.allow_spinning','0')
    session=ort.InferenceSession(str(folder/'model.onnx'),sess_options=options,providers=['CPUExecutionProvider'])
    if name=='nli':
        cfg=json.loads((folder/'config.json').read_text())
        assert cfg['id2label']['0']=='contradiction'
    def run(texts):
        seqs=tok.encode_batch(texts)
        batch={'input_ids':np.array([s.ids for s in seqs],dtype='int64'),
               'attention_mask':np.array([s.attention_mask for s in seqs],dtype='int64'),
               'token_type_ids':np.array([s.type_ids for s in seqs],dtype='int64')}
        out=session.run(None,{k.name:batch[k.name] for k in session.get_inputs()})[0]
        if name=='embed':
            pooled=(out*batch['attention_mask'][:,:,None]).sum(axis=1)
            return (pooled/np.linalg.norm(pooled,axis=1,keepdims=True)).astype('float32')
        logits=np.exp(out-out.max(axis=1,keepdims=True))
        return logits[:,0]/logits.sum(axis=1)
    return run

def rank(pool,emb,k=4,threshold=.60):
    docs=np.array([p.doc for p in pool])
    links={}
    for start in range(0,len(pool),128):
        sims=emb[start:start+128]@emb.T
        for j,row in enumerate(sims):
            i=start+j
            row[docs==docs[i]]=-1
            for index in np.argpartition(-row,k)[:k]:
                if row[index]<threshold:continue
                pair=tuple(sorted([i,int(index)]))
                links[pair]=round(float(row[index]),6)
    return sorted([(-v,i,j) for (i,j),v in links.items()])

def progress(*args):
    print(time.strftime('%H:%M:%S'),*args,file=sys.stderr,flush=True)

def main(args):
    pool=[p for p in inventory() if usable(p)]
    progress('retained',len(pool))
    vectorize=model('embed',args.download,args.threads)
    seq=sorted(range(len(pool)),key=lambda k:len(pool[k].q))
    emb=np.zeros((len(pool),384),dtype='float32')
    for i in range(0,len(seq),48):
        part=seq[i:i+48]
        emb[part]=vectorize([pool[j].q for j in part])
        if i%2400==0:progress('embedded',i+len(part))
    links=rank(pool,emb)
    progress('candidate pairs',len(links))
    if args.limit: links=links[:args.limit]
    if args.neighbors:
        for neg,i,j in links: print(json.dumps([-neg,pool[i].location(),pool[j].location()]))
        return
    infer=model('nli',args.download,args.threads)
    # Keep first window similarity-ranked. Within each window, batch by length.
    for first in range(0,len(links),200):
        group=links[first:first+200]
        group.sort(key=lambda r:len(pool[r[1]].text())+len(pool[r[2]].text()))
        for x in range(0,len(group),4):
            block=group[x:x+4]
            scores=infer([(pool[a].text(),pool[b].text()) for _,i,j in block
                           for a,b in [(i,j),(j,i)]])
            for t,(neg,i,j) in enumerate(block):
                a,b=scores[t*2:t*2+2]
                print(json.dumps([-neg,round(float(a),5),round(float(b),5),
                                  pool[i].location(),pool[j].location()]),flush=True)
        progress('scored',first+len(group))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--limit',type=int,default=10000)
    p.add_argument('--threads',type=int,default=2)
    p.add_argument('--neighbors',action='store_true')
    p.add_argument('--download',action='store_true')
    main(p.parse_args())
