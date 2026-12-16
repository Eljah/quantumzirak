"""Extract vector points from the two published PDFs. Run from the module directory."""
from pathlib import Path
import csv, hashlib, sys, subprocess
import numpy as np
import fitz

root=Path(sys.argv[1] if len(sys.argv)>1 else 'cache')
root.mkdir(parents=True,exist_ok=True)

def document(name,url,sha):
    f=root/name
    if not f.exists():
        subprocess.run(['curl','-fsSL','--retry','2',url,'-o',str(f)],check=True)
    assert hashlib.sha256(f.read_bytes()).hexdigest()==sha
    return fitz.open(f)

def out(name,header,rows):
    with open('data/cavity_'+name+'.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header.split(','))
        w.writerows(rows)

fmt=lambda r: f'{r:.6f}'
cx=lambda r: (r.x0+r.x1)/2
cy=lambda r: (r.y0+r.y1)/2
names=('Cc1','Cs1','Cc2','Cs2','Sc1','Ss1','Sc2','Ss2')
D=document('herrmann.pdf','https://arxiv.org/pdf/1002.1284','e72ecfa80830c7997c4ca982583e9aeaf7caf5fe1c87176ddfba27ea7a4c5ea1')
a=D[5].get_drawings()
fig5={'Ss2':800,'Sc2':1164,'Ss1':1528,'Sc1':1892,'Cs2':2256,'Cc2':2620,'Cs1':2984,'Cc1':3340}
points={}
uncertainty={}
for name,b in fig5.items():
    bottom,zero,top=[a[b-j]['rect'] for j in (34,11,12)]
    x0=bottom.x0
    yscale=400/(bottom.y0-top.y0)
    markers=[]
    for j in range(b,b+64):
        if a[j]['type']!='fs':break
        r=a[j]['rect']
        t=2650+450*(cx(r)-x0)/bottom.width
        y=(zero.y0-cy(r))*yscale
        markers.append((j,t,y))
    assert len(markers)==(63 if name=='Cs1' else 64)
    last=b+len(markers)
    for j,t,y in markers:
        r=a[j]['rect']
        half=[q['rect'].height+r.height/2 for q in a[last:last+4*len(markers)]
              if q['rect'].width<.01 and abs(q['rect'].x0-cx(r))<.01 and q['rect'].height>2
              and (abs(q['rect'].y1-r.y0)<.01 or abs(q['rect'].y0-r.y1)<.01)]
        assert len(half)==2 or (len(half)==1 and name=='Cs1')
        uncertainty[name,j]=np.mean(half)*yscale
    points[name]=markers

# Independent copy of the same vectors in Figure 4, in the order written in the PDF.
b=D[4].get_drawings()
compare=[]
for base,axis,first,second in [(40,7,'Cc1','Cs1'),(153,120,'Sc1','Ss1'),(378,345,'Cc2','Cs2'),(274,232,'Sc2','Ss2')]:
    r=b[axis]['rect']; center=b[axis+21]['rect']; top=b[axis+20]['rect']
    for label,coord in [(first,'x'),(second,'y')]:
        raw=[]
        for j in range(base,base+64):
            z=b[j]
            if z['color'][0]>.5:break # omit the red weighted-average marker
            assert z['type']=='fs'
            v=z['rect']
            raw.append(400*((cx(v)-r.x0)/r.width-.5) if coord=='x' else 400*(center.y0-cy(v))/(r.y0-top.y0))
        offers=[]
        for target,tr in points.items():
            compare_to=[v for j,t,v in tr if len(raw)==64 or abs(t-3059.53)>.02]
            if len(compare_to)!=len(raw):continue
            err=np.asarray(raw)-np.asarray(compare_to)
            offers.append((np.mean(err**2)**.5,np.max(np.abs(err)),target))
        (rmse,delta,match),runner=sorted(offers)[:2]
        assert delta<.17 and runner[0]>10
        compare.append((label,match,len(raw),fmt(delta),fmt(rmse),fmt(runner[0])))
out('audit','figure4,figure5,n,max_abs_e18,rmse_e18,runnerup_rmse_e18',compare)
allrows=[]
for name in names:
    for j,t,val in points[name]:
        day=min(range(64),key=lambda k:abs(points['Cc1'][k][1]-t))
        ref=points['Cc1'][day][1]
        assert abs(t-ref)<.01
        allrows.append(('Optical',day+1,fmt(ref),name,fmt(val),fmt(uncertainty[name,j]),6,j))

N=document('springer.com.pdf','https://static-content.springer.com/esm/art%3A10.1038%2Fncomms9174/MediaObjects/41467_2015_BFncomms9174_MOESM1172_ESM.pdf','889b9028f9ba601efa1d5e1b63989a6e835f576fe8b5bf59c89bcf0780c28f49')
byrow={}
for name,(page,b) in zip(names,[(0,0),(1,0),(1,1315),(2,0),(2,1316),(3,0),(3,1316),(4,0)]):
    a=N[page].get_drawings()
    s=a[b:b+1315]
    red=[(b+j,z['rect']) for j,z in enumerate(s) if z['fill'] and z['fill'][0]>.9 and z['fill'][1]<.1]
    blue=[z['rect'] for z in s if z['fill'] and z['fill'][2]>.7 and z['fill'][0]<.1 and z['rect'].width<.4]
    assert len(red)==191 and len(blue)==382
    bottom,center,top=[s[j]['rect'] for j in (0,3,6)]
    scale=12000/(bottom.y0-top.y0) # nHz
    for k,(j,p) in enumerate(red):
        t=(cx(p)-bottom.x0)*400/bottom.width
        above,below=blue[2*k:2*k+2]
        assert abs(cx(p)-cx(above))<.11 and abs(cx(p)-cx(below))<.11
        assert abs(cy(p)-above.y1)<.22 and abs(cy(p)-below.y0)<.22
        assert abs(cy(p)-(above.y0+below.y1)/2)<.16 or (name=='Cs1' and k==188)
        sigma=(below.height-below.width)*scale # lower stem always in frame
        byrow[k,name]=(t,(center.y0-cy(p))*scale,sigma,page+1,j)
for name in names:
    for k in range(191):
        t,val,sigma,page,j=byrow[k,name]
        ref=np.mean([byrow[k,l][0] for l in names])
        assert abs(t-ref)<.19
        allrows.append(('Microwave',k+1,fmt(ref),name,fmt(val),fmt(sigma),page,j))
out('points','site,subset,plot_day,channel,value,error,page,vector',allrows)
print('Reconstructed',len(allrows),'observations')
