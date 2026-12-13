"""Test alternative readings of one pair of events, without wall-clock times."""
import json
from evidence import verify
from timing import Rule, conflicts, project

CITES=[
    ('oj-stmnt',509,515,'bleeding at my house and then','phone out of the Bronco'),
    ('oj-stmnt',539,541,'with Kato','phone'),
    ('oj-stmnt',974,990,'dripped','kitchen','napkin'),
    ('oj_depo2',8848,8868,'returned from the Bronco','went in the kitchen','drink of water'),
    ('oj_depo2',9130,9154,'Kato was looking','wiped my hand','The limousine'),
    ('oj_depo3',730,737,'later on','after you went out','Bronco','Correct.','cell phone case'),
    ('oj_depo3',749,750,'came back from the Bronco','kitchen','I think he went before me'),
    ('oj_depo3',2068,2091,'first time','Yes.','counter by my sink','pinkie','flashlight'),
    ('oj_depo3',2126,2139,'dripping','No.','talking to Kato','immediately was exiting'),
    ('oj_depo8',1294,1306,'and then','Bronco','pinkie','counter top','A: Yes.'),
    ('oj_depo8',1380,1406,'case','already in my bag','inaccurate','correct.'),
    ('oj_depo8',1570,1593,'assumption','anywhere else'),
    ('nov25-96',753,768,'then I went','saying that and more'),
    ('nov25-96',1961,2004,'you left out something','whatever that is','mobile phone'),
    ('nov25-96',4101,4119,'Sustained','anywhere else','No, not that I recall'),
    ('jan13-97',1179,1198,'whatever that is','the little package','um'),
    ('dec17-96',584,584,'after rummaging','looking for the cell phone'),
    ('dec17-96',624,644,'misstated','then was in the house',"doesn't know what happened when"),
    ('gj_pt1',1999,2016,"DIDN'T EVEN GET INTO THE KITCHEN",'YOU STAY IN THE DOOR','KAELIN'),
    ('mar22',3394,3416,'flashlight','a foot maybe','hallway still','six or seven feet'),
    ('kk_depo1',5291,5337,'cupboard','never','15 seconds',"wasn't out of my sight"),
    ('nov19-96',2812,2826,'threshold','clock','foyer'),
    ('nov19-96',2874,2888,'dab blood','No.'),
    ('nov19-96',5993,6007,'never fully','Okay.'),
    ('jan21-97',2154,2161,'pinkie','kitchen counter'),
    ('jan21-97',2584,2599,'rummaged','10:03')]
# Conditional readings, deliberately distinct tokens until the two identifications
# are made. One rank means "strictly earlier", never one second.
RULES=[
    Rule('interview_then','tape_recollection','tape_retrieval',1),
    Rule('same_departure_trip','tape_retrieval','sworn_retrieval',0,0),
    Rule('sworn_return_before_kitchen','sworn_retrieval','kitchen_observation',1),
    Rule('day_eight_identification','kitchen_observation','tape_recollection',0,0)]
# Times from the Simpson Matter pages, rounded down with a short lead-in.
VIDEOS=[(2,1055457,'h8eBVuJw_6g',139.70),(2,1055598,'h8eBVuJw_6g',594.42),
        (3,1057402,'7Ey-ribJvi4',1544.48),(3,1058279,'Xju8eXeFas0',1240.42),
        (8,1077960,'YWIOe6HafSM',2110.16),(8,1077961,'YWIOe6HafSM',2163.11)]

def possible(rs):
    return project(rs,'tape_recollection','tape_retrieval') is not None

def alternatives():
    # Stronger than just dropping the match: allow real bleeding before notice.
    earlier=[*RULES[:3],Rule('onset_before_notice','tape_recollection','kitchen_observation',1)]
    return {
        'literal_possible':possible(RULES),
        'minimal_conflicts':conflicts(RULES),
        'possible_if_omitted':{r.name:possible([x for x in RULES if x!=r]) for r in RULES},
        'earlier_onset_later_notice_possible':possible(earlier),
        'item_type_is_a_constraint':False,
        'independent_witness_required':False}

def run():
    return dict(alternatives(),anchors=verify(CITES),media=[
        dict(transcript=f'https://www.thesimpsonmatter.com/depositions/o-j-simpson-day-{d}/#u-{uid}',
             seconds=sec,video=f'https://www.youtube.com/watch?v={vid}&t={int(sec)-5}s')
        for d,uid,vid,sec in VIDEOS])
if __name__=='__main__':
    print(json.dumps(run(),indent=2,sort_keys=True))
