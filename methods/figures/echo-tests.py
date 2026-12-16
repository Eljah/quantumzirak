from reportlab.pdfgen import canvas
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from reportlab.lib.utils import simpleSplit
from pathlib import Path
import csv,math
for k,s in [('R','NotoSans-Regular'),('B','NotoSans-Bold')]:fm.registerFont(TTFont(k,'/usr/share/fonts/truetype/noto/'+s+'.ttf'))
fm.registerFont(TTFont('D','/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'))
W,H=A4;L=43;B=W-43;A=B-L
c=canvas.Canvas('reports/echo-tests.pdf',pagesize=A4)
c.setTitle('Где возникают совместные ошибки в H2');c.setAuthor('Ретроспективный анализ • 16.12.2026')
nav='#112D40';teal='#006F70';rust='#AD4823';mid='#455D6D';pale='#F0F5F6';line='#CFDCDE'
def col(a):return HexColor(a)
def text(x,y,s,size=10,f='R',clr=nav,a='l'):
 if f!='D' and any(t in s for t in '−≈'):
  import re
  spans=[(part,'D' if part in ['−','≈'] else f) for part in re.split('([−≈])',s) if part]
  w=sum(fm.stringWidth(t,font,size) for t,font in spans)
  x-={'r':w, 'l':0, 'c':w/2}[a]
  for t,font in spans:
   text(x,y,t,size,font,clr)
   x+=fm.stringWidth(t,font,size)
  return
 c.setFont(f,size);c.setFillColor(col(clr));getattr(c,{'r':'drawRightString','l':'drawString','c':'drawCentredString'}[a])(x,H-y,s)
def ln(x,y,x2,y2,cl=line,th=.55,dash=[]):
 c.setLineWidth(th);c.setStrokeColor(col(cl));c.setDash(dash);c.line(x,H-y,x2,H-y2);c.setDash([])
def rect(x,y,w,h,cl=pale):
 c.setFillColor(col(cl));c.rect(x,H-y-h,w,h,stroke=0,fill=1)
def para(y,s,sz=10.3,h=15,w=A,x=L,cl=nav,f='R'):
 for t in simpleSplit(s,f,sz,w):text(x,y,t,sz,f,cl);y+=h
 return y
def top(n,side,title):
 text(L,34,'КВАНТОВЫЕ ИЗМЕРЕНИЯ     /     ПОВТОРНЫЙ АНАЛИЗ',8.5,'B',teal)
 text(B,34,side,8.5,'B',mid,'r');ln(L,46,B,46,nav,1.05)
 text(L,80,title,21.6,'B');ln(L,800,B,800,nav,.9)
 text(L,817,'16 декабря 2026 г.     /     Пересчёт по опубликованным данным',8.3,'R',mid)
 text(B,817,f'0{n}   /   01',8.5,'B',nav,'r')
def sec(y,t):text(L,y,t,13.5,'B')
def link(y,s,url):
 text(L,y,s,8.6,'R',teal);w=fm.stringWidth(s,'R',8.6);c.linkURL(url,(L,H-y-3,L+w,H-y+10),relative=0)
def table(y,head,rows,xs,step=23,mark=-1,sz=9.6):
 rect(L,y,A,step,nav)
 for i,s in enumerate(head):text(L+xs[i],y+step*.68,s,8.7,'B','#FFFFFF','r' if i else 'l')
 y+=step
 for j,row in enumerate(rows):
  if j==mark:rect(L,y,A,step,'#E2F1EE')
  elif j%2==0:rect(L,y,A,step,pale)
  for i,s in enumerate(row):text(L+xs[i],y+step*.69,str(s),sz,'B' if j==mark else 'R',teal if j==mark else nav,'r' if i else 'l')
  y+=step
 ln(L,y,B,y);return y
def csvs(name,raw=False):
 return list(csv.DictReader(open('echo-tests/'+('data' if raw else 'results')+'/'+name+'.csv')))
def dot(x,y,co,r=2.4,sq=False):
 if sq:rect(x-r,y-r,2*r,2*r,co)
 else:
  c.setFillColor(col(co));c.circle(x,H-y,r,stroke=0,fill=1)
def plot(x,y,w,h,xt,yt,xlim,ylim,lgx=False,lgy=False):
 def scale(v,l,lg):
  f=math.log if lg else float
  return (f(v)-f(l[0]))/(f(l[1])-f(l[0]))
 X=lambda v:x+scale(v,xlim,lgx)*w
 Y=lambda v:y+h-scale(v,ylim,lgy)*h
 for v,label in yt:
  ln(x,Y(v),x+w,Y(v));text(x-7,Y(v)+3,label,8.3,'R',mid,'r')
 for v,label in xt:
  ln(X(v),y+h,X(v),y+h+3,mid);text(X(v),y+h+14,label,8.4,'R',mid,'c')
 ln(x,y+h,x+w,y+h,mid,.7)
 return X,Y
def trace(pts,co,si=False,connect=True,r=2.6):
 if connect:
  for a,b in zip(pts[:-1],pts[1:]):ln(*a,*b,co,1.3)
 if r:
  for a,b in pts:dot(a,b,co,r,si)
def legend(y,labels,xs):
 for i,(x,t) in enumerate(zip(xs,labels)):
  dot(x,y-3,(teal,rust)[i],2.6,i==1);text(x+8,y,t,9,'B')
def fnum(v,k):return f'{float(v):.{k}f}'.replace('.',',').replace('-','−')
def end():c.showPage()
top(1,'H2     /     24 000 ЗАПУСКОВ','Какие кубиты ошибаются вместе?')
para(106,'В 1 368 запусках зеркальных схем Quantinuum H2 на выходе ошиблись ровно два бита. В 667 случаях соответствующие кубиты были соединены в крайнем слое двухкубитных операций. При случайной перестановке схем внутри групп с тем же числом кубитов и глубиной ожидалось в среднем 45 совпадений.',10.65,15.4)
sec(186,'Совпадение ошибочной пары со связями схемы')
legend(210,['Количество совпадений','Среднее при перестановке схем'],[L+4,278])
dat=csvs('pairs')
for i,r in enumerate(dat):
 y=232+i*34
 text(L,y+9,['Последний слой','Предпоследний','Третий с конца','Четвёртый с конца'][i],9.5,'B')
 for j,k in enumerate(['paired','empirical_null_mean']):
  v=float(r[k]);a=159+v*.519
  rect(159,y+j*11,a-159,8,[teal,rust][j]);text(a+5,y+7+j*11,fnum(v,0 if j==0 else 1),8.5,'B',[teal,rust][j])
para(383,'В 50 000 перестановках наборы измерений каждой схемы перемещались целиком. Для последнего слоя центральные 95 % контрольных значений лежали от 32 до 60. У зеркальных схем первый и последний слои соединяют те же пары. Определить момент возникновения ошибки нельзя.',9.7,14.2,cl=mid)
sec(450,'Проверка на всех запусках, включая полные возвраты')
para(472,'Для каждой пары я сравнил, как часто оба бита ошибались в одном запуске и в разных запусках той же схемы. Затем вычел средний результат остальных пар. Такая разность учитывает индивидуальную частоту ошибок каждого бита.',10.05,14.6)
table(524,['Слой от конца','Разность, п. п.','95%-й интервал','Групп с ростом'],[[str(i+1),fnum(r['difference_pp'],3),fnum(r['low95_pp'],3)+' … '+fnum(r['high95_pp'],3),r['positive_groups']+' из 19'] for i,r in enumerate(csvs('connected'))],[11,211,367,497],20,0)
para(643,'Интервалы получены повторной выборкой 950 схем связей внутри 19 групп. Один и тот же эксперимент используется в обеих проверках.',9.6,13.6,cl=mid)
rect(L,682,A,69,'#E3F2EF')
text(L+10,701,'Есть ли порог скорости роста связей?',10,'B',teal)
para(720,'При большем пиковом приросте охвата за слой доля ошибок не увеличилась. Этот показатель отражает возможные пути влияния. Скорость распространения квантовой информации за секунду по нему определить нельзя.',9.4,12.8,A-20,L+10)
link(772,'Quantinuum • Phys. Rev. X 15, 021052 (2025) • рис. 9','https://doi.org/10.1103/PhysRevX.15.021052')
link(772,'Исходные данные и схемы H2','https://github.com/Quantinuum/random-circuit-sampling/tree/b108bb9555ad01520f6543c10aee4e477f218fa4') if False else None
text(385,772,'Расчёты в архиве echo-tests.zip',8.6,'R',mid)
end()
c.save()
