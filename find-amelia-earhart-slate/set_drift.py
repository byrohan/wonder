"""Audit the Lexington navigator's vector average. Python standard library only."""
import cmath
import math

# From the final 16 printed rows on NARA RG 38 report p.76, also RG 181 p.82.
# Degrees true toward which current sets, and drift speed in knots. 'None' is
# coded zero for the primary test. Flagged 324/3.1 is index 11 (zero-based).
OBS = [(97,.5), (353,.9), (276,.6), (238,.9), (None,0.),
       (257,1.1), (337,.4), (102,.8), (51,2.), (242,.5), (295,.8),
       (324,3.1), (270,1.1), (262,.7), (0,1.), (300,.3)]
FLAG=11
CALM=4


def vector(bearing, speed):
    # Complex real axis points north, imaginary points east.
    return cmath.rect(speed, math.radians(bearing or 0))


def polar(z):
    return abs(z), math.degrees(cmath.phase(z))%360


def mean(rows):
    return sum(vector(*o) for o in rows)/len(rows)


def without(*indices):
    return [o for i,o in enumerate(OBS) if i not in indices]


def bound(rows):
    """Triangle inequality with speed and set each rounded to printed precision."""
    # |(s+e)u(a+d)-s u(a)| <= |e| + s*2*sin(|d|/2).
    # Even allow a 'None' row to differ by up to 0.05 kt.
    return abs(mean(rows)) + .05 + 2*math.sin(math.radians(.25))*sum(s for _,s in rows)/len(rows)


def dot(x,y):
    return (x*y.conjugate()).real


def witness():
    """Find minimum maximal speed perturbation for the exact printed vector.

    Project the required change onto a normal to each nonzero course. The
    largest required/available projection ratio is a lower bound on the
    largest speed perturbation. Saturate contributing rows in that projection,
    then solve for the leftover parallel change. Validate equality directly.
    """
    target = (vector(314,.45)-mean(OBS))*len(OBS)
    directions = [vector(a,1) if a is not None else 0j for a,_ in OBS]
    def ratio(n):
        return abs(dot(n,target))/sum(abs(dot(n,d)) for d in directions)
    n = max([1j*d for d in directions if d], key=ratio)
    if dot(n,target)<0:
        n=-n
    limit=ratio(n)
    delta=[math.copysign(limit, dot(n,d)) if abs(dot(n,d))>1e-12 else 0. for d in directions]
    residual = target-sum(e*d for e,d in zip(delta,directions))
    parallel = [i for i,d in enumerate(directions) if d and abs(dot(n,d))<=1e-12]
    for i in parallel:
        delta[i]=dot(residual,directions[i])/len(parallel)
    assert max(map(abs,delta)) <= limit+1e-12 < .05 and delta[CALM]==0
    rows = [(a,s+e) for (a,s),e in zip(OBS,delta)]
    assert abs(mean(rows) - vector(314,.45))<1e-12
    assert [round(s,1) for _,s in rows] == [s for _,s in OBS]
    return limit,delta


def report():
    print("Case                                    kt    true deg  mean upper limit*")
    for name,rows in [("Final sixteen", OBS),("Drop doubtful",without(FLAG)),
                      ("Drop None",without(CALM)), ("Drop both",without(FLAG,CALM)),
                      ("Previous row replaces None",[(180,.2)]+without(CALM)),
                      ("Previous row replaces doubtful",[(180,.2)]+without(FLAG))]:
        speed,course=polar(mean(rows))
        print(f"{name:34} {speed:.6f}   {course:7.3f}  {bound(rows):.6f}")
    print("* If each speed rounded to 0.1 kt and each course to 1 degree")
    limit,delta=witness()
    print(f"Minimax speed correction {limit:.8f} kt to match 0.45 at 314 exactly")
    print("One feasible set of corrections in row order:", *(f"{d:+.8f}" for d in delta))
    effects=[abs(mean(OBS)-mean(without(i))) for i in range(len(OBS))]
    print("Single-row influence in kt, descending")
    for i in sorted(range(len(OBS)),key=effects.__getitem__,reverse=True)[:4]:
        print("row",i+1,OBS[i],round(effects[i],6))
    print(f"Extrapolated separation if sustained for 14 days: {effects[FLAG]*336:.3f} NM")
    assert effects.index(max(effects))==FLAG
    assert max(bound(without(FLAG)),bound(without(CALM,FLAG)))<.445
    assert math.isclose(abs(mean(OBS)),.45117016,abs_tol=1e-8)
    # Cross-check the complex convention with independent component sums.
    north = math.fsum(s*math.cos(math.radians(a or 0)) for a,s in OBS)/16
    east = math.fsum(s*math.sin(math.radians(a or 0)) for a,s in OBS)/16
    assert abs(complex(north,east)-mean(OBS)) < 1.e-14


if __name__=="__main__":
    report()
