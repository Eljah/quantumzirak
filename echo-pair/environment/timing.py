"""Audit all O3 file boundaries against LIGO-DCC external timing diagnostic lists."""
from pathlib import Path
from tempfile import TemporaryDirectory
import csv, hashlib, re, subprocess, sys

PDFS = {
    'O3a': ('https://dcc.ligo.org/public/0164/T1900799/002/Appendix_O3A.pdf',
            '7e4eb72ece5b70519f14a90d85bd17f6c699e3ab2fd60ed92a322e348c0e9b0b',13,21),
    'O3b': ('https://dcc.ligo.org/public/0177/T2100286/005/Appendix_O3B.pdf',
            '143ead30f8e071fa17be76e4f5cea182fb6be5c000b36bfdce11967a2fad6b68',12,28)
}

def windows(directory, run):
    url, expected, nh, nl = PDFS[run]
    p = directory / Path(url).name
    if not p.exists():
        subprocess.run(['curl','-fsSL','--max-time','60','--retry','3','-o',str(p),url],check=True)
    assert hashlib.sha256(p.read_bytes()).hexdigest()==expected
    txt = subprocess.check_output(['pdftotext','-layout',str(p),'-'],text=True)
    data={'H1':[], 'L1':[]}
    for line in txt.splitlines():
        for m in re.finditer(r'(\d{10})\s+(\d{10})',line):
            a,b=map(int,m.groups())
            assert a<=b
            data['H1' if m.start()<50 else 'L1'].append((a,b))
    assert len(data['H1'])==nh and len(data['L1'])==nl
    return data

def main(files, directory):
    checks={run:windows(directory,run) for run in PDFS}
    times=[('2019-04','O3a',int(t)) for t in Path('april_gps.txt').read_text().split()]
    with open(files) as f:
        times.extend((r['month'],r['run'],int(r['gps'])) for r in csv.DictReader(f)
                     if r['site']=='H1' and r['run'] in PDFS)
    assert len(times)==28
    with open('timing.csv','w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(['month','run','file_gps','site','n_flags','n_overlaps','closest_gap_seconds','closest_flag_start','closest_flag_stop'])
        for m,run,t in times:
            for site,windows_for_site in checks[run].items():
                # Conservative handling of endpoint contact and zero-length flags.
                distances=[(max(0,a-t-4096,t-b),a,b) for a,b in windows_for_site]
                out.writerow([m,run,t,site,len(distances),sum(d==0 for d,_,_ in distances),*min(distances)])

if __name__=='__main__':
    with TemporaryDirectory() as temp:
        main(sys.argv[1] if len(sys.argv)>1 else '../data/files.csv',
             Path(sys.argv[2]) if len(sys.argv)>2 else Path(temp))
