"""CSV data from Herbert (2023), doi:10.17632/nr4vt4h8gt.4, CC BY-NC 3.0."""
from pathlib import Path
from hashlib import file_digest
import requests, time
BASE='https://data.mendeley.com/public-files/datasets/nr4vt4h8gt/files/'
FOLDER=Path("cache/lepas")
FILEIDS={
    'Feb25_animation.mp4': ('a5a21a93-1546-4bf2-86a8-267555afeb55','8fdfb02c9abbc26209ec0bf913f2b28e799536f2af0ef466cc49f849f2ce9589'),
    'Lepas supplemental Commons.docx': ('4a5032eb-4776-41a2-a2b4-5642c20b1157','b0f120ea056d93db861416e38737fc01c8f545b4b7dc7aa88db118ba91d17340'),
    'All_Drifters_Simulated_Trajectories_fromApr5.csv': ('758d2e02-e5b9-4287-8a20-ca6d01f4b2d0', '3fa54216924b292cf8b2a47ffb3c2ba09a5af2d58293baf83c35c3d8b116a8aa'),
    'All_Drifters_Simulated_Trajectories_fromFeb25.csv': ('b38d27f7-5f4e-4bd6-926f-20335f32d343', '0a51063fbd2eddc022b8393c8fe2eae7983ba690418a3fc1c1f7bba21d5821e1'),
    'All_Drifters_Simulated_Trajectories_fromJan17.csv': ('6611c1af-f03f-4d3c-8ba2-f71c8c082b06', 'ebb086d9178270bbada440642102cf3041b0e468e8bf6f566683a8e6039784c6'),
    'DTWscore_fromApr5.csv': ('4019201a-7891-492f-b8f9-2cd7e1c5a274', 'd7463139f88e06188ebacd1297d802e4b8bbfbffe44f389c560c197d4f24de8a'),
    'DTWscore_fromFeb25.csv': ('52895c04-3263-4c5c-a1f3-66e12fb7f678', 'badcb62f8cef43ab317b20d9339f3baa31faa6571e2787edd6ba7064f771d294'),
    'DTWscore_fromJan17.csv': ('c2f8b1ad-93fd-495f-9092-a8adcfd48a92', 'b7aef88071686a7e60ecd55e7b6c9a62a2a4887d4603fb88d26f287634674845'),
    'Isotope_day_interpolate.csv': ('a0c09585-a09b-4c18-9ae8-291af1eb0f64', 'bc9806f071e54697811ae3bf91c0ff481d598a5792d579bae03f9a1c8a32e194'),
    'Isotope_day2.csv': ('0788a0aa-a8b4-4d35-9fc1-4cdbd1c4222e', '5539161374130f143f6f822e658119ea0eb174e96fc27d4f3fc2991c926f4f29'),
}

def get(name):
    i,h=FILEIDS[name]
    p=FOLDER/name
    FOLDER.mkdir(exist_ok=True,parents=True)
    if not p.exists():
        tmp=p.with_suffix('.part')
        for trial in range(4):
            start=tmp.stat().st_size if tmp.exists() else 0
            try:
                hdr={'Range':f'bytes={start}-'} if start else {}
                with requests.get(BASE+i+'/file_downloaded',headers=hdr,stream=True,timeout=(20,100)) as r:
                    r.raise_for_status()
                    if r.status_code==206 and not r.headers['Content-Range'].startswith('bytes '+str(start)+'-'):
                        raise ValueError('range')
                    with tmp.open('ab' if r.status_code==206 else 'wb') as f:
                        for chunk in r.iter_content(1024*1024):f.write(chunk)
                break
            except requests.RequestException:
                if trial==3:raise RuntimeError('Could not retrieve '+name) from None
                time.sleep(5*(1+trial))
        with tmp.open('rb') as f:
            if file_digest(f,'sha256').hexdigest()!=h: raise ValueError(name)
        tmp.rename(p)
    else:
        with p.open('rb') as f:
            if file_digest(f,'sha256').hexdigest()!=h: raise ValueError(name)
    return p
if __name__=='__main__':
    for key in sorted(FILEIDS,key=lambda s:(s.startswith('All'), 'Feb25' not in s)):
        if key.endswith('.csv'): print(get(key),flush=True)
