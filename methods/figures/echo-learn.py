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
c=canvas.Canvas('reports/echo-learn.pdf',pagesize=A4)
c.setTitle('Что можно узнать из записи измерений');c.setAuthor('Ретроспективный анализ • 16.12.2026')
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
 text(L,817,'16 декабря 2026 г.     /     Численный опыт по работе Agrawal и соавторов',8.3,'R',mid)
 text(B,817,f'0{n}   /   04',8.5,'B',nav,'r')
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
 return list(csv.DictReader(open('echo-learn/'+('data' if raw else 'results')+'/'+name+'.csv')))
def ru(v,nd=2):
 return f'{float(v):,.{nd}f}'.replace(',',' ').replace('.',',')
base='https://github.com/Eljah/quantumzirak/tree/main/echo-learn'

def note(y,t,s,h=83):
 rect(L,y,A,h,'#E3F2EE')
 text(L+13,y+21,t,11.6,'B',teal)
 end=para(y+39,s,9.8,14,A-25,L+13)
 assert end<y+h+9,(end,y+h)
def panel(y,h,xr,yr,xx,yy,labels,series,nd=1):
 x0=L+36;w=A-46
 def X(v):return x0+(v-xr[0])*w/(xr[1]-xr[0])
 def Y(v):return y+h-(v-yr[0])*h/(yr[1]-yr[0])
 text(L,y-17,labels[0],8.6,'B',mid)
 for v in yy:
  ln(x0,Y(v),B-10,Y(v),mid if v==0 else line,.65)
  text(x0-8,Y(v)+3,ru(v,nd).replace('-','−'),8.4,'R',mid,'r')
 for a in xx:
  z=X(a);ln(z,y+h,z,y+h+3,mid)
  text(z,y+h+14,str(a).replace('.',',').replace('-','−'),8.4,'R',mid,'c')
 text((x0+B)/2,y+h+30,labels[1],8.5,'R',mid,'c')
 xp=B-6
 for name,cl,points,dots in reversed(series):
  text(xp,y-17,name,8.6,'B',cl,'r')
  xp-=fm.stringWidth(name,'B',8.6)+10
  ln(xp-11,y-20,xp+2,y-20,cl,1.8)
  xp-=25
 for name,cl,points,dots in series:
  coords=[(X(x),Y(v)) for x,v in points]
  for ((x1,y1),(x2,y2)) in zip(coords,coords[1:]):ln(x1,y1,x2,y2,cl,1.22)
  if dots:
   for x1,y1 in coords:
    c.setFillColor(col(cl));c.circle(x1,H-y1,1.82,fill=1,stroke=0)
def linepoints(key,fieldx,fieldy,**kw):
 return [(float(r[fieldx]),float(r[fieldy])) for r in csvs(key) if all(r[k]==str(v) for k,v in kw.items())]

def dot(x,y,r,cl):
 c.setFillColor(col(cl));c.circle(x,H-y,r,stroke=0,fill=1)
def src(y,s,file):link(y,s,base.replace('tree','blob')+'/'+file)
def legendtext(y,s):return para(y,s,9.3,13,cl=mid)

top(1,'13     /     ЗАКОН СОХРАНЕНИЯ','Как прочитать заряд по 22 битам')
para(110,'В цепочке из 18 кубитов подготовили суперпозицию с 9 или 10 единицами. Вентили могут перемещать единицы, сохраняя их общее число. Сможем ли мы узнать это число по результатам измерений в разные моменты?')
note(169,'Один точный ответ без обучения','В выбранной схеме измерены 153 из 306 позиций. Ни в одном слое нет всех 18 показаний. Достаточно сложить 20 битов и вычесть ещё два. Равенство выполняется для каждого допустимого исхода идеальной схемы.',88)
sec(289,'Какие измерения нужны в схеме номер 10')
text(L,310,'При вероятности измерения 0,5 на каждой позиции. Слои идут сверху вниз.',9.3,'R',mid)
mask=next(r['mask'] for r in csvs('cut_masks',True) if r['seed']=='10' and r['p_pct']=='50')
signs={(int(r['t']),int(r['i'])):int(r['sign']) for r in csvs('cut_weights') if r['p_pct']=='50' and r['seed']=='10'}
for j in range(18):text(89+26*j,340,str(j),8,'B',mid,'c')
text(L,340,'Кубит',8,'B',mid)
for t in range(17):
 yy=357+15.6*t
 text(L+19,yy+2.8,str(t),8.2,'R',mid,'r')
 if t%2==0:rect(75,yy-7.5,26*18,15,'#F1F6F8')
 for j in range(18):
  xx=89+26*j
  if mask[18*t+j]=='0':continue
  sign=signs.get((t,j),0)
  if sign:
   dot(xx,yy,6.25,teal if sign>0 else rust)
   ln(xx-3.2,yy,xx+3.2,yy,'#FFFFFF',1.45)
   if sign>0:ln(xx,yy-3.2,xx,yy+3.2,'#FFFFFF',1.45)
  else:dot(xx,yy,2.1,'#8FA8B7')
for xx,cl,word in [(L+6,teal,'Сложить'),(L+114,rust,'Вычесть'),(L+224,'#8FA8B7','Измерено, в сумму не входит')]:
 dot(xx,632,4.1,cl);text(xx+10,635,word,9,'R',mid)
para(674,'Сумма пересекает цепочку слева направо. Локальный закон сохранения позволяет переносить границу суммирования через вентиль. При движении назад меняется знак. Так полное число единиц удаётся прочитать и без одновременного измерения всех кубитов.')
legendtext(744,'Нумерация начинается с нуля. Пустые места означают отсутствие измерения. В схеме без ошибок формула сработала на всех 128 000 контрольных записях.')
src(783,'Точная формула, доказательство и проверка на записях   /   CUT.md','CUT.md')
c.showPage()

top(2,'13     /     РАЗМЕР СИСТЕМЫ','Когда появляется точная формула')
para(110,'Для семи размеров цепочки проверено по 10 000 случайных наборов мест измерения. Считаем долю наборов, где закон сохранения гарантирует ответ для любой допустимой записи. Углы вентилей знать не требуется.')
def curve(size):
 return [(round(100*float(r['p'])),100*float(r['signed'])) for r in csvs('crossing_grid') if int(r['L'])==size and .35<=float(r['p'])<=.65]
panel(205,185,(35,65),(0,100),[35,40,45,50,55,60,65],[0,25,50,75,100],('Доля наборов с гарантией, %','Вероятность измерения одной позиции, %'),[('6 кубитов',rust,curve(6),False),('18 кубитов',mid,curve(18),False),('128 кубитов',teal,curve(128),False)],0)
sec(464,'Как меняется граница при увеличении цепочки')
qs={(int(r['L']),float(r['quantile'])):float(r['p']) for r in csvs('crossing_quantiles') if r['rule']=='signed'}
table(486,['Кубитов','Гарантия в 10%','В 50%','В 90%','Ширина, п. п.'],[[str(L0),*[ru(100*qs[L0,q])+'%' for q in (.1,.5,.9)],ru(100*(qs[L0,.9]-qs[L0,.1]))] for L0 in (6,18,64,128)],[9,177,270,374,498],22,3)
legendtext(619,'Ширина — расстояние от 10% до 90% по горизонтальной оси. При 128 кубитах переход от 49% к 51% измеряемых позиций меняет долю гарантированных ответов с 23,66% до 75,65%.')
note(666,'Что означает резкий переход','Он возникает уже из расположения измерений и сохранения заряда. Если общая формула отсутствует, отдельные записи по-прежнему могут определить заряд точно. Этот график не измеряет момент физического коллапса.',88)
src(783,'Семь размеров, интервалы и перебор малых цепочек   /   CROSSING.md','CROSSING.md')
c.showPage()


top(3,'13     /     ОБУЧЕНИЕ','Что дали дополнительные примеры')
para(110,'Сравниваем одну схему с разными местами измерений. В статье три показанных режима дают 97,9% суммы квадратов расхождений сети с оптимумом при 18 кубитах. Здесь сеть обучена заново на сгенерированных записях, отдельно для каждого режима.')
acc={(r['p'],r['decoder'],int(r['train'])):r for r in csvs('accuracy')}
def get(k,m,n=0,key='conditional_pct'):
 r=acc.get((str(k/10),m,n))
 return '…' if r is None else ru(r[key])
sec(185,'Вероятность правильно определить заряд, %')
table(207,['Доля измерений','LSTM, 64 тыс.','LSTM, 512 тыс.','Без фаз','Оптимум'],[[str(10*k)+'%',get(k,'lstm128',64000),get(k,'lstm128',512000),get(k,'erase'),get(k,'optimal')] for k in (1,2,3)],[9,202,316,405,498],24)
legendtext(326,'Обе сети имеют 128 ячеек. Количество строк указано для двух зарядов вместе. Вариант без фаз использует известные вероятности переходов. В столбце «Оптимум» учтена интерференция.')
sec(390,'Как меняется точность при выборе модели наблюдателя')
def quality(m):
 return [(int(round(float(r['p'])*100)),float(r['conditional_pct'])) for r in csvs('accuracy') if r['decoder']==m]
panel(438,126,(10,50),(50,100),[10,20,30,40,50],[50,60,70,80,90,100],('Точность, %','Вероятность измерения, %'),[('Средние переходы',rust,quality('sep'),True),('Без фаз',mid,quality('erase'),True),('Оптимум',teal,quality('optimal'),True)],0)
legendtext(624,'При 10% просуммированы все 1 048 576 записей. Для остальных точек на 128 000 отложенных записях измерено среднее условной вероятности успеха. Все алгоритмы видят одинаковые записи.')
note(671,'Что удалось проверить на 320 тысячах строк','При 10% измерений отдельная сеть с 512 ячейками дала '+get(1,'lstm512',320000)+'% верных решений. Отставание от оптимума составило '+get(1,'lstm512',320000,'gap_pp')+' п. п. Эта точка относится к одной схеме. Для проверки общего прогноза нужно усреднение по схемам и частотам измерений.',90)
src(783,'Выборки, точность и независимая проверка   /   TRAINING.md','TRAINING.md')
c.showPage()

top(4,'13     /     ФИЗИЧЕСКАЯ ГИПОТЕЗА','Изменит ли одно чтение другой бит?')
para(110,'В схеме из 18 кубитов меняем одно действие. В половине запусков после первого слоя читаем кубит 11 и игнорируем ответ. В остальных пропускаем это чтение с сохранением длительности. Затем смотрим, как часто получаем единицу на кубите 14.')
note(175,'Что отличает две гипотезы','Обычное локальное измерение не меняет эту вероятность. Если каждое чтение дополнительно стирает фазу всех кубитов в базисе Z, вероятность меняется. Контрольный кубит 0 в обеих моделях должен сохранять свою статистику.',85)
sec(304,'Прогноз для частоты единицы')
ws=sorted(csvs('witness'),key=lambda r:(-int(r['wire']),-int(r['Q'])))
table(326,['Заряд','Кубит','Локально','Общая дефазировка','Разница, п. п.'],[[r['Q'],r['wire'],ru(100*float(r['usual']))+'%',ru(100*float(r['extra']))+'%',ru(r['deviation_pp'])] for r in ws],[9,118,219,375,498],24,0)
sec(490,'Сколько нужно запусков')
para(517,'Основной тест использует заряд 10 и кубит 14. В каждой паре один запуск с чтением и один без него. Числа ниже показывают вероятность обнаружить полную дополнительную дефазировку при двустороннем тесте с уровнем значимости 5%.')
for j,r in enumerate([r for r in csvs('power',True) if r['Q']=='10' and r['lambda']=='1.0' and int(r['pairs']) in [5000,10000,12000,16000]]):
 yy=578+j*22;v=float(r['power'])
 text(L,yy+8,ru(r['trials'],0)+' запусков',9.1,'R',mid)
 rect(L+107,yy,320,10,pale);rect(L+107,yy,320*v,10,teal)
 text(B-6,yy+8,ru(100*v)+'%',9.1,'B',nav,'r')
note(677,'Что предстоит проверить на приборе','Это расчёт для идеальной подготовки состояний. Похожий сдвиг могут вызвать помехи от считывания, нагрев и дрейф. Для вывода о физическом механизме потребуются контрольные измерения.',83)
src(783,'Два независимых расчёта и условия эксперимента   /   WITNESS.md','WITNESS.md')
c.showPage();c.save()

