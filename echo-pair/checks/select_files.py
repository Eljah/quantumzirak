"""Rebuild manifest from duty cycle, GPS metadata and official GWOSC checksums."""
import csv, datetime as dt, json, subprocess, sys
from pathlib import Path
MONTHS={'2017-07':'O2','2019-06':'O3a','2019-09':'O3a','2019-12':'O3b',
        '2020-02':'O3b','2023-07':'O4a'}
def download(base,name,route):
    path=base/name
    if not path.is_file():
        subprocess.run(['curl','-fsSL','--retry','3','--max-time','90',
                        'https://gwosc.org/archive/'+route,'-o',str(path)],check=True)
    return path.read_text()
def select(base):
    for month,run in MONTHS.items():
        start=int((dt.datetime.strptime(month,'%Y-%m')-dt.datetime(1980,1,6)).total_seconds())+18
        end=start+7*86400
        release=run+'_4KHZ_R1'
        md5={r.split()[1].split('/')[-1]:r.split()[0] for r in
            download(base,run+'.txt',f'md5/{release}/strain-hdf.txt').splitlines() if r.strip()}
        both=[]
        for site in ('H1','L1'):
            info=json.loads(download(base,month+site+'.json',f'links/{release}/{site}/{start}/{end}/json/'))
            assert (info['dataset'],info['GPSstart'],info['GPSend'])==(release,start,end)
            both.append({r['GPSstart']:r for r in info['strain']
                if r['format']=='hdf5' and r['duration']==4096 and r['sampling_rate']==4096
                and r['duty_cycle']==100 and start<=r['GPSstart']<=end-4096})
        days={}
        for t in sorted(both[0].keys() & both[1].keys()):
            days.setdefault(both[0][t]['UTCstart'][:10],t)
        assert len(days)>=5
        for t in list(days.values())[:5]:
            for table in both:
                r=table[t]
                yield [run,month,t,r['detector'],r['UTCstart'],md5[Path(r['url']).name],r['url']]
if __name__=='__main__':
    base=Path(sys.argv[1])
    base.mkdir(exist_ok=True,parents=True)
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow(['run','month','gps','site','start_utc','md5','url'])
    w.writerows(select(base))
