"""Joint compatibility of telephone episodes with the order of a recollection.

A necessary-condition screen, not a reconstruction of the drive.
"""
import itertools, json
from dataclasses import dataclass
from evidence import verify
from calls import solve, AFTERNOON, NIGHT, CITES as CARRIER

CITES = CARRIER + [
    ('oj-stmnt', 14, 23, 'anonymous', 'STAR'),
    ('oj-stmnt', 438, 461, '6:30', 'I left a message', 'no new messages', 'Kato', 'Eight-something', 'burger'),
    ('oj_depo8', 2202, 2215, 'Saturday', 'running together'),
    ('oj_depo8', 2784, 2807, 'golf match', 'running together'),
    ('oj_depo8', 2876, 2891, 'she had left me a message', '8:00 something'),
    ('oj_depo8', 2946, 2959, 'after golf', 'change of message'),
    ('oj_depo8', 3041, 3062, 'during the same drive', 'back from golf'),
    ('nov22-96', 5233, 5275, '2:12', 'home number', 'Florida', '2:23', '2:24', 'still in the car'),
    ('nov22-96', 5859, 5881, 'She had left me a message', 'Yes'),
    ('nov22-96', 5991, 6021, '7:53', 'home number', '8:58 and 8:59'),
    ('nov25-96', 74, 96, 'home phone', '8:58', '8:59'),
    ('nov25-96', 136, 213, '6:56', '8:55', '1856', '2055', '305 cell'),
    ('nov25-96', 326, 361, 'anybody', 'out of town'),
    ('nov25-96', 627, 687, 'recital', 'Bronco', 'left me a message', 'Kato', '10:03', "That's incorrect"),
    ('nov25-96', 972, 1020, 'front yard', '2:12, 2:13', '10:03'),
    ('jun21', 2518, 2568, '6:56', '8:55', 'incoming', '10:03', '33 seconds'),
    ('nov19-96', 1926, 1946, '189', '9:37', "McDonald's"),
]

def seconds(m):
    h, m = map(int,m.split(':'))
    return (h * 60 + m) * 60

@dataclass(frozen=True)
class Attempt:
    time: str
    line: str
    dest: str
    @property
    def t(self):
        return seconds(self.time)

# Only the attempts directed to the girlfriend in the passages above.
# At 20:58-59 counsel describes the destinations inconsistently. Keep both
# possibilities as unknown. M, H are line attributions in the cited account.
ATTEMPTS = [
    Attempt('14:12','M','LA'), Attempt('14:13','M','FL'),
    Attempt('14:22','M','FL'), Attempt('14:22','M','FL'),
    Attempt('14:23','M','LA'), Attempt('14:24','M','FL'),
    Attempt('19:53','H','?'), Attempt('20:58','H','?'),
    Attempt('20:59','H','?'), Attempt('22:03','M','LA'),
    Attempt('22:03','M','FL')]
CHECK = [seconds('18:56'),seconds('20:55')]
CALLBACK = seconds('21:37')
FIRST = seconds('18:30')

def episodes(span=1):
    """Include all pairs up to span displayed minutes apart on a single line."""
    return [(a,b) for a,b in itertools.combinations(ATTEMPTS,2)
            if a.line == b.line and b.t-a.t <= span*60]

def label(a,b):
    return f'{a.time}-{b.time} {a.line} {a.dest}/{b.dest}'

def possible(a,b, *, after=True, mobile=True, forwarded=True, meal=True):
    # Relaxed time costs, even allowing check and second call to coincide.
    # These are necessary conditions only. The largest slack favors the account.
    if after and a.t+59 < FIRST: return False
    if mobile and a.line != 'M': return False
    if meal and b.t > CALLBACK+59: return False
    if forwarded and not any(b.t <= c+59 and (not meal or c <= CALLBACK+59) for c in CHECK):
        return False
    return True

def frontier(a,b):
    flags = ['after', 'mobile', 'forwarded', 'meal']
    minimal = []
    for k in range(5):
        for removed in itertools.combinations(flags,k):
            if any(set(g).issubset(removed) for g in minimal): continue
            if possible(a,b,**{key:False for key in removed}):
                minimal.append(removed)
    return minimal

def analyze():
    m = seconds('22:03')
    end = m + solve(NIGHT)['ends'][-1][0]
    return {
        'nearby_pairs':{label(a,b):frontier(a,b) for a,b in episodes()},
        'strict_wide_all_same_line_pairs':[label(a,b) for a,b in episodes(1440) if possible(a,b)],
        'earliest_first_start_minus_latest_forward_start_seconds':m-(max(CHECK)+59),
        'earliest_pair_end_minus_latest_forward_start_seconds':end-(max(CHECK)+59),
        'earliest_first_start_minus_latest_callback_start_seconds':m-(CALLBACK+59),
        'earliest_pair_end_minus_latest_callback_start_seconds':end-(CALLBACK+59),
        'afternoon_pair_end_min_s_from_1422':solve(AFTERNOON)['ends'][-1][0],
        'verified_passages':verify(CITES)
    }

if __name__=='__main__':
    print(json.dumps(analyze(),indent=2,sort_keys=True))
