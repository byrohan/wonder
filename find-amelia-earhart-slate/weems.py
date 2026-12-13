"""A 1935 airborne Sun trial, checked by interpolating pilotage fixes.

Numerical observations read from Weems figures 1 and 2, pp 75–76.
The original eleven series errors are authoritative for the first test.
A manual re-reduction is an alternate treatment of the same measurements.
"""
from pathlib import Path
from hashlib import sha256
import subprocess
import numpy as np
import ephem
from scipy.interpolate import PchipInterpolator
from morning import SHOT

DOCS={'weems.pdf':('https://journals.lib.unb.ca/index.php/ihr/article/download/27832/1882520588/1882520834',
                   '16749c0960c54800482a06d022d33f957f7758a47e696f67e647d3108fc551f9'),
      'pan35.pdf':('https://tighar.org/Projects/Earhart/Archives/Documents/Reports/NoonanPanAm.pdf',
                   '7801c2c3dafe79bb7642f10d22160d727d4e6b30dfb1fff26576250919976f45')}


def fetch():
    root=Path('sources')
    root.mkdir(exist_ok=True)
    for name,(url,digest) in DOCS.items():
        f=root/name
        if not f.exists():
            subprocess.run(['curl','-fsSL','--max-time','120','--proto','=https','--proto-redir','=https',
                            '--max-filesize','30000000','-o',str(f),url],check=True)
        assert sha256(f.read_bytes()).hexdigest()==digest


# Top two digits always integer minutes or degrees. Last two seconds or minutes.
T=np.array([
    [2330,2415,2450,2535,2610,2640,2710,2740,2820,2840],
    [4515,4600,4640,4735,4820,4900,4940,5020,5100,5135],
    [5,115,200,240,315,340,405,430,500,545],
    [2125,2225,2250,2320,2350,2410,2430,2450,2520,2540],
    [4500,4625,4705,4735,4825,4850,4920,4950,5040,5105],
    [1635,1720,1750,1815,1900,1920,1955,2035,2110,2135],
    [1340,1440,1625,1700,1735,1800,1840,1900,1920,1940],
    [3705,3745,3830,3915,3945,3945,4100,4200,4230,4305],
    [5900,5955,6030,6145,6230,6305,6340,6400,6420,6440],
    [2850,2930,3015,3045,3120,3140,3215,3310,3330,3400],
    [4335,4405,4430,4455,4520,4540,4610,4630,4655,4720]])
H=np.array([
    [5307,5206,5232,5307,5226,5257,5253,5142,5142,5201],
    [5049,5112,5050,4807,4937,5022,4933,4847,4635,4954],
    [4753,4806,4819,4714,4853,4815,4847,4732,4822,4803],
    [4519,4343,4318,4500,4434,4507,4456,4415,4432,4345],
    [4125,3927,3933,4002,3933,3904,3943,3959,4025,3917],
    [3348,3333,3346,3305,3258,3452,3327,3434,3243,3310],
    [2204,2305,2354,2231,2150,2135,2211,2053,2114,2123],
    [1649,1730,1849,1747,1744,1744,1715,1610,1654,1637],
    [1251,1134,1141,1239,1240,1345,1021,1034,1039,1028],
    [610,604,552,552,556,520,550,614,500,455],
    [125,232,322,223,223,218,108,127,320,158]])
HOUR=np.array([18,18,19,19,19,20,21,21,21,22,22])
MEAN=np.array([5225.3,4946.6,4808.4,4426.9,3946.8,3335.6,2204,1716.4,1143.2,543.3,205])
CHECK=np.array([[1100,3223,8623],[1135.25,3303,8520],[1171,3350,8410],
                [1212,3433,8241],[1235,3453,8156],[1262.5,3453,8156],
                [1307,3545,8018],[1346,3641,7854],[1377.5,3716.5,7806]])
HS=np.array([5330,5115,4828,4513,4135.5,3742,3339,2936.5,2555,2128,1700,1224,749.5,333])
REF=np.array([.5,.5,.5,1,1,1,1,1.5,2,2.5,3,4.5,6.5,14])


def unpack(d):
    return (d//100)*60+d%100


def solar(t,pressure=0):
    # Interpolate positions, not the altitude itself. Leave geometric
    # height at zero. Use the apparent centre correction from Weems below.
    o=ephem.Observer()
    o.pressure=pressure
    start=ephem.Date('1935/9/30 00:00')
    out=[]
    for z in t.ravel():
        y,x=[np.interp(z,CHECK[:,0],unpack(d)/60) for d in CHECK[:,1:].T]
        o.lat=np.radians(y);o.lon=np.radians(-x)
        o.date=start+z/1440
        out.append(np.degrees(float(ephem.Sun(o).alt))*60)
    return np.reshape(out,t.shape)


def errors():
    t=HOUR[:,None]*60+unpack(T)/60
    h=unpack(H)
    # Interpolate correction vs altitude to allow for the final, low series.
    a=solar(t)
    corr=PchipInterpolator(unpack(HS)[::-1]-REF[::-1],REF[::-1])(a)
    return h-(a+corr)


def check():
    assert len(SHOT)==11 and sum(SHOT)==-34 and np.mean(abs(SHOT))==14
    t=HOUR[:,None]*60+unpack(T)/60
    err=errors()
    line=unpack(H)-solar(t,1013)
    print('group, printed Hs minus readded mean in arcmin, mean time min GCT, printed error, re-reduced error with tabular or standard pressure')
    for j in range(11):
        print(j+1,np.round([unpack(MEAN)[j]-unpack(H[j]).mean(),t[j].mean(),SHOT[j],
                           err[j].mean(),line[j].mean()],3))
    for name,z in [('printed',SHOT),('table',err.mean(1)),('pressure',line.mean(1)),('singles',err.ravel())]:
        print(name,'signed mean, mean absolute, SD, RMS, maximum absolute',
              np.round([z.mean(),np.mean(abs(z)),z.std(),np.sqrt(np.mean(z*z)),np.max(abs(z))],3))
    print('solar minus Weems at 20 min knots',np.round(solar(np.arange(1100,1361,20))+REF-unpack(HS),2))


if __name__=='__main__':
    fetch()
    check()
