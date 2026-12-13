"""Separate the photographed fleece, requested cashmere and evening descriptions."""
from itertools import product
import json
from evidence import verify

CITES=[
    ('oj_depo5',1132,1143,'dark sweat suits','positive','classic'),
    ('oj_depo5',1152,1167,'exercise video','short pants','keep','gave it back','wardrobe'),
    ('oj_depo5',1176,1183,'other dark athletic pants','not that','ski closet'),
    ('nov25-96',8141,8149,'June 12','I was not','dark sweat suit'),
    ('nov25-96',8155,8184,'2219','May 25','their clothes'),
    ('nov25-96',8192,8213,'2219','wearing','Yes.'),
    ('nov25-96',8232,8245,"wasn't mine","didn't ask",'2219'),
    ('nov25-96',8284,8295,'provided','never returned','never took','never saw'),
    ('nov25-96',8301,8312,'dark sweat suit',"didn't have any"),
    ('jan13-97',613,624,'Bugle Boy','warm-up','Reebok'),
    ('jan13-97',640,657,'white stripe','cashmere','black sweatsuit','At no time'),
    ('jan13-97',3392,3406,'white zipper','refreshed'),
    ('jan13-97',3425,3434,'I kept','cashmere','telling her','never kept'),
    ('jan13-97',3439,3451,'pajama','someone else took','cotton','At no time'),
    ('dec04-96',3773,3787,'Reebok','Bullock','New York','DKNY'),
    ('dec04-96',3789,3811,'cashmere','previously','pilled','Yes, I did'),
    ('dec04-96',3857,3867,'2219','zip-front','Yes'),
    ('dec04-96',3901,3921,'2226','2219','never returned'),
    ('dec04-96',3979,4001,'gift','custom','Yes'),
    ('dec04-96',4003,4017,'May 27','leave','left it there'),
    ('dec04-96',4111,4131,'personal use',"didn't see everybody"),
    ('dec04-96',4137,4151,'2219','white piping','striping',"No, it doesn't"),
    ('jan14-97',3136,3149,'sole wardrobe','May 25','black'),
    ('jan14-97',3161,3178,'never wore','wrong size','keep','No.','New York'),
    ('jan14-97',3179,3190,'black cotton','at least one','2219'),
    ('jan14-97',3196,3214,'D&K','Bullocks','cotton fleece','Reebok'),
    ('jan14-97',3214,3236,'2226','Cotton fleece','2220','Reebok'),
    ('jan14-97',3260,3284,'770','third day','cotton fleece'),
    ('jan14-97',3286,3292,'four photographs',"No, he didn't"),
    ('jan14-97',3320,3328,'no idea','kept','Yes'),
    ('jan14-97',3335,3341,'mixture','cotton-synthetic'),
    ('jan14-97',3374,3378,'cotton blend','probably'),
    ('jan14-97',3411,3420,'see','crew',"No, I didn't"),
    ('gj_pt1',728,747,'burger','dark outfit','cotton'),
    ('ph_jul05',2673,2693,'warmup','could not','dark blue or black','long sleeves'),
    ('mar22',1237,1260,'sweat outfit','dark blue or black','cotton','shoes','No.'),
    ('kk_depo1',2177,2187,'dark sweat','white zipper','nook'),
    ('kk_depo2',2843,2853,'zipper','jogging','white','black pants'),
    ('kk_depo2',4168,4192,'same outfit','zipper','driveway'),
    ('nov19-96',1428,1448,'hardball','recital','white zipper','jogging'),
    ('nov19-96',3074,3076,"McDonald",'same outfit','dark sweat suit'),
    ('oj_depo2',10608,10642,'black pants','recital','7:30','50 minutes'),
    ('oj_depo2',10652,10664,'hung them up','golf pants','blue pants'),
    ('oj_depo3',6673,6689,'recital','something to see'),
    ('oj_depo3',6736,6753,'seeing the kids','word that means the same','spend time','No.'),
    ('oj_depo3',6779,6798,'Kicked back','recital','Yes','I changed'),
    ('mar27',2993,3002,"didn't let me see",'daughter','upset'),
    ('nov19-96',3566,3576,'hardball','preliminary hearing','grand jury','No.'),
    ('nov19-96',4669,4671,'hardball','said it before'),
    ('nov22-96',5507,5527,'picture','running around','last film'),
    ('oj_depo9',7662,7677,'flowers','picture','Outside'),
    ('oj_depo3',7618,7636,'hundred','$20','burger'),
    ('oj_depo3',7754,7780,'additional 20','change','Gave it to Kato'),
    ('kk_depo1',3363,3367,'dinner','another 20'),
    ('kk_depo1',3381,3399,'another 20','gave me the change','One bag'),
    ('nov19-96',1834,1852,'I paid','handed it back','He did'),
    ('oj_depo3',1032,1042,'$10 tip','20 percent'),
    ('mar29',5039,5053,'twenty','two fives','Yes'),
    ('nov20-96',2412,2416,'20 percent','Right hand')
]

def histories():
    # Fix the stylist's evidence as assumptions. Allow an old top in memory.
    # "Available" means available to Simpson on June 12, not necessarily owned.
    items=('ordered_cashmere','old_top','filmed_fleece')
    cashmere={'ordered_cashmere','old_top'}
    for referent,available,worn,zipper,piping in product(items, (False,True),
                                            (*items,'different'), (False,True),(False,True)):
        if piping or worn=='ordered_cashmere':continue
        if worn=='filmed_fleece' and not available:continue
        kept=referent!='ordered_cashmere' and referent in cashmere
        yield dict(referent=referent,available=available,worn=worn,zipper=zipper,piping=piping,
                   possible_kept_cashmere=kept,kept_cashmere_is_film_top=kept and referent=='filmed_fleece')

def money(meal):
    # In cents. The meal price is unknown. Include only the two transfers.
    if not 0<meal<2000:raise ValueError('meal must leave change from a twenty')
    first_twenty=2000
    restaurant=2000
    returned=restaurant-meal
    travel=first_twenty+restaurant-meal-returned
    tip=travel-2*500
    return dict(meal_change_to_kaelin=returned,available_for_skycap=travel,tip=tip)

def run():
    rows=list(histories())
    return dict(verified=verify(CITES),
        filmed_fleece_worn_possible_values=sorted({r['worn']=='filmed_fleece' for r in rows}),
        possible_kept_cashmere=sorted({r['referent'] for r in rows if r['possible_kept_cashmere']}),
        possible_same_kept_cashmere_and_film_top=any(r['kept_cashmere_is_film_top'] for r in rows),
        film_top_allows_white_zipper=any(r['zipper'] for r in rows if r['worn']=='filmed_fleece'),
        film_top_allows_white_piping=any(r['piping'] for r in rows if r['worn']=='filmed_fleece'),
        tips_if_change_returned=sorted({money(p)['tip'] for p in range(1,2000)}),
        prices_tested=1999)
if __name__=='__main__':print(json.dumps(run(),indent=2))
