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
c=canvas.Canvas('reports/echo-decode.pdf',pagesize=A4)
c.setTitle('Цена восстановления информации');c.setAuthor('Ретроспективный анализ • 16.12.2026')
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
 return list(csv.DictReader(open('echo-decode/'+('data' if raw else 'results')+'/'+name+'.csv')))
def ru(v,nd=2):
 return f'{float(v):,.{nd}f}'.replace(',',' ').replace('.',',')
base='https://github.com/Eljah/quantumzirak/tree/main/echo-decode'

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
def label(x,y,t):text(x,y,t,8.6,'B',mid)
def src(y,s,file):link(y,s,base.replace('tree','blob')+'/'+file)
def pct(v):return ru(float(v),2)+'%'
def sign(v,n=2):return ('+' if float(v)>0 else '')+ru(v,n).replace('-','−')
def legendtext(y,s):return para(y,s,9.2,13,cl=mid)

top(1,'11     /     GOOGLE QUANTUM AI','Когда больше данных мешает прогнозу')
para(111,'На процессоре из 70 кубитов измерили все биты. Один из них скрыли от алгоритма. По программе схемы и части остальных результатов он предсказывал скрытый бит. Сравним, что меняется при увеличении доступной записи и точности расчёта.')
sec(179,'Одна серия измерений, разные способы расчёта')
para(202,'В этой серии плотность двухкубитных вентилей равна 0,7. Приближённый алгоритм хранит состояние цепочки в виде матричного произведения (MPS). Чем выше размерность связи, тем больше корреляций он может представить.',9.9,14)
bits=[0,11,23,35,47,59,69]
curves={chi:linepoints('monitored_accuracy','bits','accuracy_percent',rho='0.7',chi=chi) for chi in ['16','32','64','128','256','exact']}
panel(289,162,(0,69),(50,62),bits,range(50,63,2),('Верные прогнозы, %','Сколько соседних битов открыто алгоритму'),
      [(name,cl,curves[k],True) for k,name,cl in [('16','MPS 16',rust),('256','MPS 256',mid),('exact','Точный расчёт',teal)]],0)
tab=[]
for key in ['16','32','64','128','256','exact']:
 v=curves[key];tab.append(('Точный расчёт' if key=='exact' else 'MPS '+key,pct(v[2][1]),pct(v[-1][1]),sign(v[-1][1]-v[2][1])))
table(502,['Расчёт','23 бита','69 битов','Разность, п. п.'],tab,[9,245,361,A-9],20,5)
note(660,'У оптимального алгоритма есть право игнорировать лишние биты','Приближённый алгоритм может это преимущество потерять. Точный расчёт идеальной схемы также не гарантирует монотонный рост на данных прибора. В этой серии он достиг 60,81% при 59 битах и 60,13% при 69.',85)
legendtext(762,'Из 168 точек рис. S18 выбран один контраст. Оценена чувствительность к оцифровке графика.')
src(783,'Hoke и соавторы, Nature (2023)    /    Оцифровка и формула вероятности','MONITORED.md')
c.showPage()

top(2,'11     /     IBM NAIROBI','Что хранится в связи двух битов')
para(111,'Вход мог быть нулём или единицей. Из 40 000 запусков по условию авторов отобрали 19 992, для которых совпали биты q4 и q1. После этого проверили все 32 подмножества пяти выходных битов. Правило чтения не знает, к какой входной серии относится запись.')
sec(183,'Лучшее чтение без дальнейшего отбора')
label(L,210,'Доступная часть записи');text(B,210,'Верно, %',8.6,'B',mid,'r')
tab={r['bits']:r for r in csvs('subsets')}
def X(a):return L+156+(a-50)*(A-209)/30
for k in range(50,81,5):
 x=X(k);ln(x,222,x,423);text(x,439,str(k),8.2,'R',mid,'c')
for j,(key,desc) in enumerate([('none','Без выходных битов'),('q2','Только q2'),('q3','Только q3'),('q6','Только q6'),('q1','Только q1 или q4'),('q6+q3','q6 и q3'),('q6+q4+q3+q2+q1','Все пять битов')]):
 v=float(tab[key]['best_pct']);y=236+j*29;cl=teal if j>=5 else mid
 text(L,y+3,desc,9.5,'B' if j>=5 else 'R',cl)
 ln(X(50),y,X(v),y,cl,2.7);dot(X(v),y,3.1,cl)
 text(B,y+3,ru(v),9.6,'B',cl,'r')
legendtext(467,'Для каждого сочетания битов отвечаем тем входом, который чаще встречался в данной таблице. Полученная верхняя граница относится к этой выборке. Равенство q1 и q4 следует из отбора.')
sec(522,'Достаточно одного сложения по модулю два')
para(546,'Когда q3 равен нулю, оставляем q6. Когда q3 равен единице, инвертируем q6. Относительно простого чтения q6 это исправляет 7 339 ответов и портит 2 450. Все пять битов вместе дают те же 15 588 правильных ответов, что и эта операция.',10,14)
para(607,'Для контроля перемешиваем соответствие q6 и q3 внутри каждой входной серии, сохраняя частоты обоих битов. Ожидаемая точность падает до 50,25%.',10,14)
note(661,'Сколько информации о входе содержат отдельные биты','Сумма двух оценок взаимной информации для q6 и q3 близка к 0,004 бита. У пары значение 0,248 бита. По этим гистограммам можно судить о распределении классической информации, но нельзя проверить сохранение неизвестной суперпозиции.',86)
src(774,'Li и соавторы, рис. 9 и 11    /    Все подмножества и проверка перестановкой','SUBSETS.md')
c.showPage()

top(3,'11     /     WILLOW','Как распределить второй проход')
para(111,'На Willow два алгоритма обработали одни и те же 6,4 млн записей. Считаем успехом верный ответ сразу для двух логических битов. Решаем, какие записи повторно декодировать с учётом корреляций ошибок, если есть ресурс лишь на часть из них.')
sec(181,'Результат на 3,2 млн отложенных записей')
para(204,'На первой половине каждой из 32 серий настроили приоритет по числу срабатываний детекторов и их сочетаниям. На второй сравнили правило со случайным отбором той же доли. Место границы при равных приоритетах учитывается усреднением.',9.9,14)
ww=[r for r in csvs('willow_budget') if r['scope']=='all' and r['model']=='DH']
def curve(field):
 return [(int(r['budget_pct']),float(r[field])) for r in ww]
panel(295,137,(0,100),(45.5,49),[0,10,25,50,75,100],[45.5,46,46.5,47,47.5,48,48.5,49],('Верны оба бита, %','Доля записей со вторым проходом, %'),
      [('По детекторам',teal,curve('smart_pct'),True),('Случайно',rust,curve('random_pct'),True)],1)
table(487,['Квота','Случайно, %','По детекторам, %','Выигрыш, п. п.'],[(r['budget_pct']+'%',ru(r['random_pct'],3),ru(r['smart_pct'],3),sign(r['benefit_pp'],3)) for r in ww],[9,205,366,A-9],20,2)
note(647,'Квота 25% даёт 30,4% прироста от полного второго прохода','В среднем выбор по детекторам даёт на 5 176 правильных пар больше случайного выбора из той же проверочной половины. Упрощённое правило только по числу срабатываний дало 46,566%. Дополнительная характеристика на этой выборке не помогла.',87)
legendtext(756,'Затраты измерены числом дополнительных проходов. Скорость и энергопотребление не измерялись.')
src(780,'Shalby и соавторы, 2026    /    План, архив v1 и разбор расчёта','WILLOW.md')
c.showPage()

top(4,'11     /     ГРАНИЦЫ ВЫВОДА','Что именно удалось восстановить')
sec(117,'Насколько устойчив выигрыш на Willow')
para(141,'При основной квоте преимущество отбора наблюдается в 26 из 32 схем. Для кода с расстоянием 4 оно заметнее. Число физических циклов у схем разных расстояний различается, поэтому причину этого различия выделить нельзя.',10,14)
ss=[r for r in csvs('willow_budget') if r['scope'].startswith('t') and r['model']=='DH']
table(201,['Расстояние кода','Базис','Улучшение, п. п.','Схем с выигрышем'],[(str(2*int(r['scope'][1])),r['scope'][-2:],sign(r['benefit_pp'],3),r['positive']+' из 8') for r in ss],[9,198,348,A-9],22)
para(336,'Если дать второй проход всем 3,2 млн записей, он исправляет 439 295 пар и портит 343 315. Это даёт 95 980 дополнительных успехов. Отдельный исправленный ответ вовсе не означает, что потерянная на устройстве фаза была физически восстановлена.',10,14)
sec(415,'Ионы. Достаточно ли точности около 78%?')
para(439,'В части опыта Landsman и соавторов проверены только три входа. Сравним схему из двух блоков с вариантом, где добавили ещё один блок и отобрали часть исходов.',10,14)
ion=csvs('coherent_ion')
table(482,['Вход','Два блока','Три блока и отбор','Сдвиг, п. п.'],[(name,pct(100*float(r['unfiltered'])),pct(100*float(r['postselected'])),sign(100*float(r['difference']))) for r,name in zip(ion,['Z+','Y+','Z−','Среднее'])],[9,189,367,A-9],21,3)
para(615,'Для трёх входов удалось построить классическую стратегию, воспроизводящую все шесть точностей. Предел 2/3 для шести равновероятных состояний из выпуска 10 здесь неприменим.',9.8,14)
note(667,'Связь с гипотезой о вычислительной природе вакуума','Алгоритм способен скрыть или выявить корреляции в уже полученной записи. Эти расчёты ограничивают выводы о том, что знает наблюдатель. По ним нельзя установить устройство вакуума, момент коллапса или выбор интерпретации измерения.',88)
src(780,'Декодирование на ионах и IBM    /    Конструкция классической модели','COHERENT.md')
c.showPage();c.save()
