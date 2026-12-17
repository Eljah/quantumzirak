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
c=canvas.Canvas('reports/echo-scan.pdf',pagesize=A4)
c.setTitle('Иттербий и стронций. Проверка по архивам');c.setAuthor('Ретроспективный анализ • 17.12.2026')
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
 text(L,817,'17 декабря 2026 г.     /     Иттербий и стронций. Проверка по архивам',8.3,'R',mid)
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
 return list(csv.DictReader(open('echo-scan/'+('data' if raw else 'results')+'/'+name+'.csv')))
def ru(v,nd=2):
 return f'{float(v):,.{nd}f}'.replace(',',' ').replace('.',',')
base='https://github.com/Eljah/quantumzirak/tree/main/echo-scan'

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
top(1,'23     /     ИТТЕРБИЙ-172','Как отбор данных меняет результат')
para(106,'Проверяем колебания доли светлых исходов четыре раза за звёздные сутки. Все 11 068 пар точек на рисунке 5.12 из диссертации Йе удалось сопоставить с записями исходной кампании. На графике отсутствуют 772 строки, содержащие 14 070 годных циклов.',10.5,15)
sec(180,'Что меняется при последовательном отборе')
a=csvs('servo_fit')
labels=['Все непустые записи','Четыре канала оптической проверки','Годны более 20% циклов','Возбуждение E3 выше 20%','Возбуждение E3 ниже 65%','Без отрезка 5 февраля, как на рисунке']
rows=[[lab,ru(v['cycles'],0),ru(100*float(v['amp4']),3),ru(v['p'],4)] for lab,v in zip(labels,a)]
table(200,['Подвыборка','Циклов','Амплитуда, п. п.','p для 3 и 4'],rows,[9,291,407,497],22,5,9.2)
legendtext(374,'Такое сочетание условий воспроизводит состав точек на рисунке. Восстановленные пороги неоднозначны. Значение p рассчитано по нашей модели с 9 999 случайными сменами знака остатков по датам UTC.')
sec(440,'Что будет, если каждый раз исключать одни сутки')
v=csvs('servo_days')
panel(483,107,(1,38),(.4,.8),[1,5,10,15,20,25,30,35,38],[.4,.5,.6,.7,.8],['Амплитуда, п. п.','Номер исключённой даты по порядку'],[(lab,cl,[(i+1,100*float(r['a4'])) for i,r in enumerate(v[j::2])],True) for j,(lab,cl) in enumerate([('Все записи',rust),('По рисунку',teal)])])
note(651,'Во всех 38 сравнениях оценка по рисунку ниже','Разрыв составляет от 0,058 до 0,141 процентного пункта. Сравнения используют общие данные. Совместная проверка третьей и четвёртой гармоник на обеих исходных выборках даёт p выше 0,05.',85)
src(762,'Диссертация, сопоставление и формулы  /  SERVO.md','SERVO.md')
src(780,'Все оценки по датам  /  servo_days.csv','results/servo_days.csv')
c.showPage()

top(2,'23     /     ДВЕ НАСТРОЙКИ ЛОВУШКИ','Что предсказывают пять точек')
para(106,'По пяти измерениям при 237 кГц оценили сдвиг уровней и масштаб считывания. Семь измерений при 202 кГц оставили для проверки. В первом прогнозе меняем сдвиг пропорционально квадрату частоты ловушки. Во втором сохраняем прежнее значение.',10.5,15)
sec(177,'Расчёт при 202 кГц без подгонки к этим точкам')
a=csvs('yb_transfer')
def sig(t,k,scale):
 return scale*abs(sum(w/64*complex(math.cos(t*k*q),math.sin(t*k*q)) for w,q in zip((9,15,5,35),(0,2,6,12))))**2
lines=[(lab,cl,[(i/50,sig(i/50,float(v['k_test']),float(v['scale']))) for i in range(161)],False) for (lab,cl),v in zip([('Квадрат частоты',teal),('Постоянный сдвиг',rust)],a)]
panel(224,161,(0,3.2),(0,.8),[0,.5,1,1.5,2,2.5,3],[0,.2,.4,.6,.8],['Вероятность возврата','Свободная эволюция, с'],lines)
for r in csvs('yeh',True):
 if r['series']!='202':continue
 x=L+36+(A-46)*float(r['t_s'])/3.2;y=385-161*float(r['p'])/.8;e=161*float(r['err'])/.8
 ln(x,y-e,x,y+e,nav,.85)
 for d in (-e,e):ln(x-2.3,y+d,x+2.3,y+d,nav,.85)
 dot(x,y,3,nav)
legendtext(443,'Тёмные точки и длины отрезков восстановлены по рисунку 7 Yeh и соавторов. Линии рассчитаны нами. Тот же тест повторили в обратном направлении. Сравниваем среднеквадратичную ошибку в процентных пунктах.')
sec(510,'Ошибка прогноза в обоих направлениях')
table(530,['Обучение и проверка','Квадрат частоты','Постоянный сдвиг'],[[f"С {v['train']} на {v['test']} кГц",ru(100*float(v['rmse'])),ru(100*float(a[j+1]['rmse']))] for j,v in [(0,a[0]),(2,a[2])]],[9,322,497],23)
note(623,'Модель с квадратом частоты даёт втрое меньшую ошибку','Преимущество сохраняется при равных весах и при удалении любой одной точки. Модуляция четвёртого ранга из прошлого расчёта сдвинула бы точки максимум на 0,214 полудлины отрезка. Её фазу эти измерения не определяют.',95)
src(747,'Обработка 12 маркеров  /  YEH.md','YEH.md')
src(765,'Формулы и сравнение прогнозов  /  TRANSFER.md','TRANSFER.md')
src(783,'Два определения коэффициента сдвига  /  SCALE.md','SCALE.md')
c.showPage()

top(3,'23     /     ЧУВСТВИТЕЛЬНОСТЬ','Когда отклики меняют знак')
para(106,'Оставим крайние повороты равными 90° и изменим только время ожидания. Смотрим, как меняется вероятность возврата при малом увеличении каждого из двух коэффициентов. Знак отклика указывает, в какую сторону сдвигается вероятность.',10.5,15)
sec(174,'Расчёт для 237 кГц с импульсами по 14,95 мкс')
x0=L+36;delta=A-46
def xpos(v):return x0+delta*(v-2.3)/.8
rect(xpos(2.656),220,xpos(2.874)-xpos(2.656),141,'#E3F2EE')
r=[u for u in csvs('yb_time') if u['us']=='14.950000' and u['fit']=='both' and 2.3<=float(u['t_s'])<=3.1]
series=[]
for lab,key,cl in [('Квадратичный сдвиг','dk',rust),('Ранг 4','dl',teal)]:
 sc=max(abs(float(v[key])) for v in r)
 series.append((lab,cl,[(float(v['t_s']),float(v[key])/sc) for v in r],False))
panel(220,141,(2.3,3.1),(-1,1),[2.3,2.5,2.7,2.9,3,3.1],[-1,-.5,0,.5,1],['Относительный отклик','Свободная эволюция, с'],series)
for tx in (2.5,3.0):ln(xpos(tx),220,xpos(tx),361,mid,.7,[2,3])
legendtext(418,'На зелёном участке от 2,656 до 2,874 с знаки различаются. Каждая производная разделена на свой максимальный модуль на графике. Пунктиром отмечены ближайшие измеренные времена. Ширина шага расчёта границ 2 мс.')
sec(485,'Насколько надёжен выбор времени')
para(510,'По двум сериям получили κ = 0,114 рад/с. Если взять номинальные 0,130 рад/с, интервал смещается к 2,330–2,522 с. При переключении угла с 90° на 35° в момент 1,15 с различие знаков сохраняется во всех 12 вариантах калибровки и длительности импульсов. Опыт при 35° в этом архиве отсутствует.',10.2,15)
note(593,'Почему мало сравнить две средние доли','При ожидании 1 с в предварительных сериях января получили 47,36% после выравнивания по оптике. При 1,15 с две серии дали 43,43% и 41,47%. Дата и настройки менялись вместе со временем ожидания. В основной анализ предварительные серии не включали.',104)
src(729,'Сравнение 1 с и 1,15 с  /  PILOT.md','PILOT.md')
src(749,'Стабильность ловушки  /  ALLAN.md','ALLAN.md')
src(769,'Все 12 комбинаций условий  /  yb_window.csv','results/yb_window.csv')
c.showPage()

top(4,'23     /     СТРОНЦИЙ-88','Проверка на другой установке')
para(106,'В опыте Shaniv и соавторов два иона стронция измеряли при 55 временах и 25 фазах последнего импульса. На каждой карте цвет показывает вероятность возврата. Угол поворота спина во всех ячейках оставался равным 90° для обоих крайних импульсов.',10.5,15)
v=csvs('sr_replay')
def heat(p):
 key=[(18,46,66),(15,102,119),(24,159,149),(171,212,159),(254,232,144)]
 p=min(1,max(0,p))*4;i=min(3,int(p));a=p-i
 return '#'+''.join('%02x'%round(x+(y-x)*a) for x,y in zip(key[i],key[i+1]))
for j,(s,field) in enumerate([('Ион 1','ion1'),('Ион 2','ion2'),('Расчёт без λ','base')]):
 x=L+32+j*160
 text(x+65,180,s,10.4,'B',nav,'c')
 for a in v:rect(x+int(a['col'])*5.2,193+(int(a['row'])-1)*3.25,5.26,3.31,heat(float(a[field])))
 for t in [0,180,360]:text(x+2.6+t/15*5.2,385,str(t)+'°',8.4,'R',mid,'c')
for m in [1,15,30,45,55]:
 text(L+26,193+(m-.5)*3.25+3,ru(m*.6,1),8,'R',mid,'r')
text(L+26,180,'мс',8,'B',mid,'r')
for i in range(130):rect(L+176+i*1.2,401,1.28,7,heat(i/129))
text(L+168,408,'0%',8.4,'R',mid,'r');text(L+340,408,'100%',8.4,'R',mid)
legendtext(431,'Слева и в центре показаны данные с рисунка 2, справа наша подгонка с одним квадратичным сдвигом. Сверху вниз растёт время ожидания. Слева направо меняется фаза поля.')
sec(486,'Ошибка на других временах, п. п.')
rows=[]
for lab,key in [('Короткие → длинные','early'),('Длинные → короткие','late')]:
 a=[r for r in csvs('sr_fit') if r['pulse_us']=='8.99' and r['sample']==key]
 rows.append([lab.replace(' → ',' на ').replace('Короткие на длинные','С коротких на длинные').replace('Длинные на короткие','С длинных на короткие')]+[ru(100*float(r['test_rmse']),3) for r in a])
table(503,['Перенос','Базовая модель','С рангом 4'],rows,[9,332,497],23)
note(601,'Дополнительный сдвиг не улучшил этот прогноз','Сдвиг четвёртого ранга немного уменьшил ошибку на всей карте. Оба переноса между короткими и длинными временами дали обратный результат. Неизвестны время суток и число испытаний в ячейках. Доказательств связи сигнала с пространственной сеткой нет.',104)
src(737,'Оцифровка и калибровки  /  SR.md','SR.md')
src(757,'Проверка модели по фазе и времени  /  PHASE.md','PHASE.md')
src(777,'Сводные результаты и повторение  /  README.md','README.md')
c.save()
