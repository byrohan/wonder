"""Reconstruct a through journey from named sightings, then compare with Simpson."""
import itertools
import json
from evidence import verify

CITES = [
    ('mar29',856,858,'1063','golf bag'),
    ('mar29',3906,3908,'1062','Louis Vitton garment'),
    ('mar29',3955,3957,'1065','black garment'),
    ('mar29',4185,4204,'668','1103 LAX','different flights'),
    ('mar29',4725,4745,'checked two bags','golf club','hanging bag','tag was pulled'),
    ('mar29',4816,4836,'1062','ORD AA 668','Chicago','11:32'),
    ('mar29',4862,4892,'my code','garment bag','Yes.'),
    ('mar29',5027,5037,'just the three','two you checked','one he carried'),
    ('mar29',5081,5091,'one black duffel','aside from the other two'),
    ('jul13',3375,3387,'Lincoln town car','Yes, I did','hotel'),
    ('jul13',3400,3417,'black garment','black duffel','1065','O.J.S.','similar'),
    ('jul13',3459,3478,'carousel','I grabbed','duffel','backseat of the town car'),
    ('jul13',3542,3547,'cellular','home','business card'),
    ('jul13',3597,3606,'duffel bag','Louis Vuitton',"didn't notice"),
    ('jul13',3956,3979,'black duffel','1064','1065','shoulder'),
    ('jul13',3998,4003,'only two','I recall','exited the plane'),
    ('jul13',4162,4167,'helped him','standing by'),
    ('jul13',4239,4241,'Louis Vuitton','Not that I recall'),
    ('dec05-96',818,822,'Jim Merrill','deposition','May 28'),
    ('dec05-96',960,984,'bench','OJS','black duffel','golf bag'),
    ('dec05-96',1058,1080,'Actually, three','home','cell','business card','office number'),
    ('jan08-97',2050,2071,'black duffel','grabbed his other bags','Two.'),
    ('jan08-97',2072,2089,'Towncar','trunk','hotel'),
    ('jan08-97',2113,2119,'Two bags','golf bag'),
    ('jan08-97',2130,2140,'business card','home','cellular','on the back'),
    ('oj_depo2',4954,4984,'suit bag','Louis Vuitton','grip','golf clubs','second grip'),
    ('oj_depo5',1216,1223,'grip','Louis Vuitton','suit','golf clubs'),
    ('oj_depo5',1322,1331,'truck','utility vehicle','sedan','None of those'),
    ('oj_depo5',1382,1401,'Merrill','My grip for sure','luggage shifting','No.'),
    ('oj_depo5',1423,1426,'folder','he gave it to me'),
    ('nov25-96',2953,2964,'blue bag','golf bag','four items','Yes.'),
    ('nov25-96',2991,2999,'checked','golf bag','Vuitton','grip','suit bag'),
    ('nov25-96',4261,4273,'black grip','O.J.S','Louis Vuitton','golf bag'),
    ('nov25-96',4290,4314,"don't recall",'he carried two items','quarrel'),
    ('nov25-96',4327,4336,'golf bag','Vuitton','waiting car','truck'),
    ('nov25-96',4366,4394,'work number',"don't believe",'travel folder','cell'),
    ('nov25-96',4400,4406,'truck','other items','Yes.')
]
# Exhibit keys are candidate identifications. A positive sighting says nothing
# about the absence of a different item. The golf cover and clubs are one piece.
ITEMS = {1062:'Vuitton',1063:'golf',1064:'grip',1065:'OJS suit bag'}
LAX = {1062:'checked',1063:'checked',1064:'cabin'}
ORD = {1063:'checked',1064:'cabin',1065:'cabin'}
SIMPSON = {1062:'checked',1063:'checked',1064:'cabin',1065:'cabin'}

def fits(*observations, exhaustive=(), merge_garments=False):
    def key(i):
        return 1062 if merge_garments and i==1065 else i
    keys=sorted({key(k) for k in ITEMS})
    for labels in itertools.product(('absent','cabin','checked'),repeat=len(keys)):
        model=dict(zip(keys,labels))
        if any(model[key(i)]!=mode for obs in observations for i,mode in obs.items()):
            continue
        if any({k for k in keys if model[k]!='absent'}!={key(k) for k in obs}
               for obs in exhaustive):
            continue
        yield model

def run():
    common=list(fits(LAX,ORD))
    return dict(verified=verify(CITES),items=ITEMS,intersection=sorted(LAX.keys()&ORD.keys()),
                union=sorted(LAX.keys()|ORD.keys()),only_LAX=sorted(LAX.keys()-ORD.keys()),
                only_ORD=sorted(ORD.keys()-LAX.keys()),positive_solutions=common,
                matches_simpson=common==[SIMPSON],
                exhaustive_at_LAX=len(list(fits(LAX,ORD,exhaustive=[LAX]))),
                exhaustive_at_ORD=len(list(fits(LAX,ORD,exhaustive=[ORD]))),
                merged_garments=len(list(fits(LAX,ORD,merge_garments=True))),
                drop_one_sighting={f'{name}-{k}':sorted({sum(v!='absent' for v in m.values())
                    for m in fits(other,{a:b for a,b in obs.items() if a!=k})})
                    for name,obs,other in [('LAX',LAX,ORD),('ORD',ORD,LAX)] for k in obs})
if __name__=='__main__': print(json.dumps(run(),indent=2))
