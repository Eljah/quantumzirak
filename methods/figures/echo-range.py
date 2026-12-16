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
c=canvas.Canvas('reports/echo-range.pdf',pagesize=A4)
c.setTitle('Где совпадают ошибки кубитов');c.setAuthor('Ретроспективный анализ • 17.12.2026')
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
 text(L,817,'17 декабря 2026 г.     /     Архивные эксперименты на квантовых устройствах',8.3,'R',mid)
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
 return list(csv.DictReader(open('echo-range/'+('data' if raw else 'results')+'/'+name+'.csv')))
def ru(v,nd=2):
 return f'{float(v):,.{nd}f}'.replace(',',' ').replace('.',',')
base='https://github.com/Eljah/quantumzirak/tree/main/echo-range'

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

def v(v,nd=2):
 return ru(v,nd).replace('-','−')
def pm(vv,nd=2):
 return ('+' if float(vv)>0 else '')+v(vv,nd)
def interval(a):
 return v(a['lo'])+' … '+v(a['hi'])
d=csvs('near_summary')
def stats(s,b):return next(q for q in d if q['group']=='all' and q['lag']=='1' and q['set']==s and q['band']==b)
top(1,'15     /     GOOGLE WILLOW','Где совпадают ошибки кубитов')
para(109,'На процессоре Willow некоторые далёкие проверки срабатывали в одном цикле чаще, чем со сдвигом. Самый интересный признак связан с направлением пары. На одинаковом расстоянии результат зависит от того, как пара расположена относительно линий считывания.')
rect(L,169,A,219,pale)
def xy(i,j):return L+22+14.5*j,191+14.5*i
q=[(int(r['x']),int(r['y'])) for r in csvs('near_positions',True)]
ab=[(4,12),(10,6)]
for a in q:
 for b in q:
  if a<b and sum((a[i]-b[i])**2 for i in [0,1])==2:ln(*xy(*a),*xy(*b),line,.85)
ln(*xy(3,13),*xy(11,5),teal,2.1)
for a in q:dot(*xy(*a),3.5,mid)
for a in ab:
 x,y=xy(*a);dot(x,y,6.3,'#FFFFFF');dot(x,y,5.1,rust)
 text(x+9 if a==ab[0] else x-20,y+3 if a==ab[0] else y+17,'(%d, %d)'%a,8.6,'B',rust,'l' if a==ab[0] else 'r')
text(L+263,201,'Пара с суммой координат 16',12.4,'B',teal)
para(224,'Две отмеченные позиции разделяет 8,49 шага сетки. При первом поиске они дали максимальный избыток среди 176 дальних пар. На других длинах схемы у этой пары эффект сохранился.',9.7,14,228,L+263)
para(315,'Показаны 48 центров проверок. Выделена геометрическая диагональ. Реальная разводка проводников установки 2024 года по этим данным неизвестна.',9.7,14,228,L+263,mid)
legendtext(409,'Строки растут вниз, столбцы вправо. Срабатывание детектора означает изменение проверяемой чётности. Несколько детекторов могут отреагировать на одну физическую ошибку.')
sec(466,'Две проверки на новых записях')
rows=[]
for lab,band in [('Все 176 дальних пар','far'),('Пара (4,12) и (10,6)','selected')]:
 a=stats('long',band);b=stats('repeat',band)
 rows.append([lab,pm(a['ppm']),pm(b['ppm']),interval(b)])
table(482,['Что сравнили','Первый набор','Повтор','Интервал повтора'],rows,[9,246,346,498],25,1)
legendtext(579,'Единицы — избыточные совпадения на миллион сравнений. Интервалы 97,5% учитывают два теста на 12 дополнительных сериях. Для всех дальних пар сразу интервал включает ноль. Для выбранной пары он выше нуля.')
para(638,'Проверено 1,6 млн запусков на одном процессоре. Восемь серий на четырёх участках кода расстояния 5 использованы для отдельной проверки направления.',10,14)
note(683,'Физический смысл','Геометрия общей электроники даёт проверяемое объяснение. Связь с направлением на чипе не определяет ориентацию в пространстве и не служит свидетельством вычислительной структуры вакуума.',82)
src(785,'Протокол, выбранная пара и агрегаты Google Willow  /  WILLOW.md','WILLOW.md')
c.showPage()

top(2,'15     /     РАССТОЯНИЕ И ВРЕМЯ','Сравниваем один цикл с соседним')
para(111,'Берём две позиции, оба направления сдвига на один цикл и все внутренние циклы записи. Повторяем расчёт, подставляя результат второй позиции из другого запуска той же схемы. Разность этих двух оценок ослабляет влияние общего расписания операций.')
sec(180,'Пример для дальних пар в длинных записях')
a=next(t for t in csvs('near_rates') if t['band']=='far' and t['set']=='long' and t['lag']=='1')
rows=[]
for n,k1,k2 in [('Тот же запуск','same_ppm','shifted_ppm'),('Другой запуск','crossSame_ppm','crossShifted_ppm')]:
 rows.append([n,v(a[k1],3),v(a[k2],3),pm(float(a[k1])-float(a[k2]),3)])
table(197,['Где второй результат','Тот же цикл','Со сдвигом','Разность'],rows,[9,241,377,498],23)
legendtext(287,'Вычитаем нижнюю разность из верхней. Получаем +2,984 на миллион по неокруглённым значениям. Это статистическая разность частот, одно событие может затронуть сразу много пар.')
sec(344,'Как падает избыток с расстоянием')
bands=['near','mid1','mid2','mid3','far']
rows=[]
for lab,band,count in zip(['Ближайшие','От 2 до 4','От 4 до 6','От 6 до 8','От 8 шагов'],bands,[72,258,380,242,176]):
 rows.append([lab,str(count),v(stats('long',band)['ppm']),v(stats('repeat',band)['ppm'])])
table(360,['Расстояние, шаги','Пар','150–250 циклов','30–130 циклов'],rows,[9,205,357,498],22,4)
legendtext(513,'Ближайшие центры находятся на расстоянии 1,41 шага. Края интервалов справа не включены. Колонки усреднены по 11 и 12 сериям с равными весами. Отладочная серия X250 в расчёт не включена.')
sec(571,'Что происходит при большем сдвиге')
rows=[a for a in d if a['set']=='long' and a['group']=='all' and a['band']=='far']
table(585,['Сдвиг, циклы']+[a['lag'] for a in rows],[['Избыток на миллион']+[pm(a['ppm']) for a in rows]],[9,190,270,350,427,498],23)
legendtext(651,'При большем сдвиге виден больший избыток. Данные допускают связь, растянутую на несколько циклов. При изменении сдвига меняется и число доступных окон.')
note(690,'Сравнение с моделью локальных ошибок SI1000','Модель даёт нулевой избыток у дальних пар. У ближайших её прогноз от 3 773 до 3 977 на миллион намного ниже результата опыта. Одной этой модели для описания установки недостаточно.',78)
src(786,'Два варианта локальной модели и вычисление ковариации  /  MODEL.md','MODEL.md')
c.showPage()

top(3,'15     /     ПОВТОРЕНИЕ НА ЧЕТЫРЁХ УЧАСТКАХ','Зависит ли эффект от направления')
para(110,'По данным Google, линии считывания Willow идут по диагоналям с постоянной суммой координат. Проверяем эту подсказку на других схемах. Сравниваем направления при одной длине отрезка, 4,24 шага. Это отдельный тест на меньшем расстоянии.')
rect(L,169,A,123,pale)
for j,(cl,t,foot) in enumerate([(teal,'Вдоль линии','Сумма координат постоянна'),(rust,'Поперёк линии','Разность координат постоянна')]):
 x0=L+57+242*j
 pts=[(x0,182),(x0-35,217),(x0+35,217),(x0,252)]
 for a,b in [(0,1),(2,3),(0,2),(1,3)]:
  active=(a,b) in ([(0,1),(2,3)] if j==0 else [(0,2),(1,3)])
  ln(*pts[a],*pts[b],cl if active else line,2.2 if active else 1)
 for z in pts:dot(*z,3.6,cl)
 text(x0+47,207,t,10.5,'B',cl)
 para(226,foot,9.1,13,127,x0+47)
text((L+B)/2,278,'Пример с четырьмя общими позициями. В основном тесте по восемь пар каждого направления.',8.7,'R',mid,'c')
sec(332,'На каждом участке положительная средняя разность')
row=[r for r in csvs('direction_units') if r['set']=='d5' and r['k']=='3']
values=[r for r in csvs('direction') if r['d']=='5' and r['k']=='3']
a0=L+100;a1=B-48
def xp(v):return a0+(a1-a0)*(v+15)/50
for v1 in [-10,0,10,20,30]:
 xx=xp(v1);ln(xx,367,xx,477,mid if v1==0 else line)
 text(xx,491,str(v1).replace('-','−'),8.5,'R',mid,'c')
text(L,356,'Участок',8.5,'B',mid)
text(B,356,'Среднее',8.5,'B',mid,'r')
text(L+190,356,'Базис X',8.7,'B',teal);dot(L+180,353,3.1,teal)
text(L+275,356,'Базис Z',8.7,'B',rust);dot(L+265,353,3.1,rust)
for j,r in enumerate(row):
 y=379+28*j
 text(L,y+3,r['unit'],9.5,'B')
 x,z=[xp(float(f['delta_ppm'])) for f in values if f['patch']==r['unit']]
 ln(x,y-2,z,y+2,mid,1)
 dot(x,y-2,3.6,teal);dot(z,y+2,3.6,rust)
 text(B,y+3,pm(r['delta_ppm']),9.6,'B',teal,'r')
text((a0+a1)/2,510,'Разность «вдоль минус поперёк» на миллион сравнений',8.8,'R',mid,'c')
legendtext(536,'Среднее по четырём участкам +16,74. Условный 95%-й интервал от +2,38 до +31,10. Участки перекрываются и используют один процессор. Это ограничивает вывод о повторяемости результата.')
sec(599,'Если сравнивать одни и те же четыре позиции')
para(622,'Дополнительно меняем только способ объединения четырёх позиций в пары, как на рисунке вверху. На большом участке получаем +32,10 и +26,86 в первом и втором наборе. На малых участках доступно всего по одной такой четвёрке. Средняя разность +52,97, а интервал от −4,80 до +110,74 включает ноль.',9.9,14)
note(690,'Как проверить причину','При той же геометрии нужно менять группировку по каналам считывания. Важно проследить, будет ли избыток совпадений перемещаться вместе с каналом. Наблюдаемая ориентация сама по себе ещё не устанавливает причину.',78)
src(786,'Геометрия, источники и контроль на тех же четырёх позициях  /  DIRECTION.md','DIRECTION.md')
c.showPage()

top(4,'15     /     НЕЗАВИСИМЫЕ АРХИВЫ','Другие причины общих сбоев')
para(110,'Дополнительные опыты показывают, почему у одновременных срабатываний могут быть разные причины. Их масштабы времени и сами наблюдаемые величины различаются. Общую оценку по всем устройствам мы не вычисляли.')
sec(180,'Quantinuum. Совпадают ли ошибки на ионах')
para(203,'В 94 800 запусках с промежуточным считыванием нашли 309 пар ошибок в конце схемы. В контроле из соседних строк архива получилось 272 пары. Одностороннее p = 0,06056. Порядок строк не гарантирует точного временного интервала.',10,14)
para(257,'В одной серии H1-1 с переворотами между измерениями у самих измеряемых ионов получено +394 одновременные единицы на миллион после двух вычитаний. Результат относится к одному протоколу. Номера регистров не дают физических расстояний.',10,14)
src(304,'Результаты по 14 сериям и проверка промежуточных регистров  /  ION.md','ION.md')
sec(340,'Caltech. Где одновременно исчезают сигналы атомов')
table(358,['Расстояние','Пар в одном кадре','Ожидание','p для избытка'],[['До 115 мкм','82','40,76','0,00005'],['От 115 до 460 мкм','376','308,72','0,00015'],['От 460 мкм','198','192,48','0,35115']],[9,267,379,498],22,2)
legendtext(466,'Из первых трёх серий взяты 3 003 кадра. Время исчезновения случайно меняли в окнах по 25 кадров. Расстояния приблизительные. Падение яркости не определяет, сохранилась ли фаза атома.')
src(508,'Обработка снимков и второй контроль с фиксированным числом потерь в кадре  /  ATOM.md','ATOM.md')
sec(545,'MIT. Внешний детектор частиц')
para(568,'Среди всплесков с меткой сцинтиллятора все десять кубитов были затронуты в 29 из 118 случаев (24,58%). Среди всплесков без такой метки — в 476 из 5 133 случаев (9,27%). Отношение частот 2,65. Числа восстановлены из опубликованного графика, индивидуальные временные метки недоступны.',10,14)
src(636,'Временные совпадения MIT, экранирование и расстояния в Fermilab  /  COSMIC.md','COSMIC.md')
note(677,'Граница вывода','Совместный сбой может быть связан с устройством считывания или окружающей средой. В исследованных данных нет признака, который требовал бы общего обновления всех квантовых состояний или выбирал бы одну интерпретацию квантовой механики.',87)
link(785,'QuantumZirak  /  Все таблицы, формулы, JAR и команды воспроизведения',base)
c.showPage()
c.save()
