"""Check the GWOSC list for selected channels, rates and timing witnesses."""
import csv, hashlib, io, subprocess, sys
from pathlib import Path
from measure import MAG

def run(local=None):
    manifests = []
    for run in ('O3','O4'):
        name = run+'_bulk_aux_channel_list.csv'
        url = 'https://git.ligo.org/gwosc/tutorials/gwosc-aux-tutorials/-/raw/main/Channels/'+name
        b = (local/name).read_bytes() if local else subprocess.check_output(['curl','-fsSL','--retry','3','--max-time','60',url])
        channels = {r['Channel']:r['Sample Rate (Hz)'] for r in csv.DictReader(io.StringIO(b.decode('utf-8')))}
        assert not any(s in c.upper() for c in channels for s in ('DUOTONE','IRIG','GPS'))
        if run=='O4':
            assert not any('MAG_' in c.upper() for c in channels)
        for s in ('H1','L1'):
            expected = {s+':PEM-EY_MAINSMON_EBAY_1_DQ':1024 if run=='O3' else 8192}
            if run=='O3':
                expected.update({MAG[s].format(ax):4096 for ax in 'XY'})
            for c,fs in expected.items():
                assert int(channels[c])==fs
                manifests.append([run,s,c,fs,hashlib.sha256(b).hexdigest(),url])
    with open('channels.csv','w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(['catalog','site','channel','fs','catalog_sha256','catalog_url'])
        out.writerows(manifests)

if __name__=='__main__':
    run(Path(sys.argv[1]) if len(sys.argv)>1 else None)
