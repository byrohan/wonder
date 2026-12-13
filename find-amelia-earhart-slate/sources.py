"""Small public inputs only. Verify every cached file, keep under sources/."""
import hashlib
from pathlib import Path
import subprocess

NODC = ("https://www.ncei.noaa.gov/data/oceans/archive/arc0051/0098060/1.2/"
        "data/0-data/disc_contents/NODC-53/sfcsd/")
JAC = 'https://tighar.org/Projects/Earhart/Archives/Research/JacobsonDatabase/'
ICO = 'https://www.ncei.noaa.gov/data/international-comprehensive-ocean-atmosphere/v3/archive/final-untrim/'
HASH = {
    'weather.pdf': '605ec808f57aaa51fb732e3308bb1b7e7b4003f309f4d03ffbcfa62962a7fe7f',
    'ocean01.gz': '5010bc91ac13dcfcd6aa169856494fd7aad98b42db3e821993699fe54fd4e4c5',
    'ocean02.gz': '774ae22afbd3c01eac53d80efacdc6da3e1b6bbb7e525d5680f32c1a339ff233',
    'ocean03.gz': '013a273147275d1323d849a0c60db757fe5d87c23073e23f5cf5925e6816a78a',
    'ocean04.gz': 'c636a4fb8b6e04d77b2f0ffdb9b9c254533ad3f740f7f95eb158ff06628b6308',
    'ocean05.gz': 'fe921a82f27449b5dcbed35c6620fffccb49913634e627fc5e2e6fcef0a430f3',
    'ocean08.gz': '0138a7f68ed6e7894d2a9d2cc84b7ad7919089f90cc47d3e498c01196223279f',
    'ocean09.gz': '0140533f39248a6754eb06b2d98ac597835d25d349b09a960c44ffd3c33f1d1d',
    'ocean10.gz': '1ea5965e5c13e620701f4b8fa70f9bcf7975c9efd697374a92e5d0561c9e3625',
    'ocean11.gz': 'f168c89bfa6dfa926b6dd19f671512d9c32cc79e10b69e37fd4f89a7597627d6',
    'ocean12.gz': '4c641582fe766637813aac70ec7e143db118dc8ccb560b7e9bb597ed9e158d7d',
    'nodc/11.dat': '77189b11c504bbc5388c85c3a8284c154176b16295057825bf96a63d5bf3c5df',
    'nodc/12.dat': '329fd49afbd7a55cda28dcd2f5043f73c0f7d4280aa162eb1c89b2833596c8ee',
    'nodc/28.dat': 'f60591028edffccfd0636833a762e8f5ac312bbfefe9abc84a7a11c2083e801e',
    'nodc/29.dat': '8d9e670eed5cd39d4238e6f5392ba321cd91e993871373d3c7a0a35b2deb4c48',
    'nodc/32.dat': '336510741f9261855025649c23e1e4fdefe14373c579e765ff40088aa8efcf91',
    'nodc/33.dat': '7ec54163cb15501f8486f22ad329e33a9f523638b4e10451364fddb883adfa19',
    'nodc/34.dat': '035bc1d503623a02edb2512921b480f2b990eacd5da07eb77d170d31c4486aa8',
    'nodc/35.dat': '9609d29017919a7022731aaefb9824d1130ffd9e7526b791787ee618d4d49296',
    'nav/COLORADO.pdf': '39e8afcdb3678cc67a5e20d66b4a18902fe2330305fdf1df4ef0fbe2b778d99b',
    'nav/CUSHING.pdf': 'c1f36df4070a8326988cb24fd48a8c52a04af23a149a8278853fde0343a37af6',
    'nav/DRAYTON.pdf': '9d519378d2b9ac00c42ff34e981321ef6bdf539e743edef38fc2cf122d686c20',
    'nav/ITASCA.pdf': '3c33e18c503193e7e0a8051c98f07e60b13c1e3893d6fb9e1738772347784fb9',
    'nav/LAMSON.pdf': 'e717ed41dc74c0202ef69f368a11d7c5ee924c5f576a937a9fed4e79352a197d',
    'nav/LEX.pdf': '8e59319f3da0fc4490a1d8edf59c4a3fd868c29031f7ffb977aeafe1e2f385c8',
    'nav/NAVEXPLA.pdf': 'd31fc8c33db71f02683be633a841468ba47411fa910fdf5f1aacaf7fc423e78a',
    'nav/ONTARIO.pdf': 'cb0c9879423ce34f8a58c5c7c873d81f7c69dd4cd551bd268a0d40ae5e4b6097',
    'nav/PBY.pdf': 'ef6368983d914834fce479daada79470063bf394a5098fee5c46cac3a00d6499',
    'nav/SWAN.pdf': 'bff12a65cc6f7aeade1ccd3157b8a7e5fe63c0137a33b30ba7d2574bc131bd00',
    'ocean06.gz': '5ed7da04fc15282157ef2d5e8aa4aa21cc08c05d36e1016f523b453afa0ae2ce',
    'ocean07.gz': '04c6a8dfc80f8cc43672117527e6d6d30513110c29658aa5f5e2a0f187e584da',
    'radio/MSG7.PDF': '448ed5c120c8a9d407fcbbfff57803e8d44e2191aecb744dc0052dbdf4928cf4',
    'radio/MSG8.PDF': 'ef6d798663f471a3f5f6e0218a3b10e3fcbbf39c22e882a817f93657cbcd6d3d',
}


def fetch(name):
    path = Path('sources') / name
    if not path.exists():
        if name=='weather.pdf':
            url = JAC+'WEATHER/WEATHER.PDF'
        elif name.startswith('nodc/'):
            url = NODC+'data/sfcsd'+path.name
        elif name.startswith('nav/'):
            url = JAC+'NAVIG/'+path.name.upper()
        elif name.startswith('radio/'):
            url = JAC+'RADIOMES/'+path.name
        elif name.startswith('ocean'):
            url = ICO+'IMMA1_R3.1.0_1937-'+path.name[5:]
        else:
            raise ValueError(name)
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix('.part')
        subprocess.run(['curl','--proto','=https','--proto-redir','=https',
                        '-fsSL','--retry','2','--retry-delay','5','--max-time','180',
                        '--max-filesize','50000000','-o',str(tmp),url],check=True)
        if hashlib.sha256(tmp.read_bytes()).hexdigest() != HASH[name]:
            raise ValueError('unexpected data from '+url)
        tmp.replace(path)
    if hashlib.sha256(path.read_bytes()).hexdigest() != HASH[name]:
        raise ValueError('checksum mismatch '+str(path))
    return path
