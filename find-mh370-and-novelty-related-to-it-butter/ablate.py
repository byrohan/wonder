"""Does the first temperature alone explain early reconstruction skill?"""
from predictability import *
def run():
    rows=[]
    day=target()[0]
    rng=np.random.default_rng(7137484)
    for fold in [0,1]:
        parts=[sample(name,fold) for name in ['nominal','left10','left20']]
        pool={key:np.concatenate([p[key] for p in parts]) for key in parts[0]}
        for name in ['nominal','left10','left20']:
            test=sample(name,1-fold)
            for kind,k in [('start',day==0),('first15',day<=15),('later',day>=24),('mean',slice(None)),('all',slice(None)),('unrelated',slice(None))]:
                train=dict(pool,t=pool['t'][:,k].copy())
                test0=dict(test,t=test['t'][:,k].copy())
                if kind=='unrelated':rng.shuffle(train['t'],axis=0)
                if kind=='mean':
                    train['t']=train['t'].mean(axis=1,keepdims=True)
                    test0['t']=test0['t'].mean(axis=1,keepdims=True)
                for r in evaluate(test0,train,rng,0,name,fold,ks=(80,)):
                    rows.append(dict(feature=kind,**r))
            print(name,fold,flush=True)
    df=pd.DataFrame(rows).round(6)
    export('ablation',df.to_dict('records'))
    print(df.groupby(['test','feature'])[['skill','rmse0','rmse','median_km0','median_km']].mean().round(4).to_string())
if __name__=='__main__':run()
