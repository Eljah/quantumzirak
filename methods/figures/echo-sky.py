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
c=canvas.Canvas('reports/echo-sky.pdf',pagesize=A4)
c.setTitle('Часы и звёздные сутки');c.setAuthor('Ретроспективный анализ • 17.12.2026')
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
 text(L,817,'17 декабря 2026 г.     /     Проверка зависимости частоты от ориентации',8.3,'R',mid)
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
 return list(csv.DictReader(open('echo-sky/'+('data' if raw else 'results')+'/'+name+'.csv')))
def ru(v,nd=2):
 return f'{float(v):,.{nd}f}'.replace(',',' ').replace('.',',')
base='https://github.com/Eljah/quantumzirak/tree/main/echo-sky'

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
top(1,'16     /     ОПТИЧЕСКИЕ ЧАСЫ','Меняется ли частота при повороте Земли?')
para(107,'Двое часов PTB используют один и тот же переход иона иттербия, но их магнитные оси направлены по-разному. За звёздные сутки лаборатория совершает полный оборот относительно далёких звёзд. Если частота зависит от ориентации, этот поворот может проявиться в разности показаний.')
sec(176,'Когда работали обе установки')
ticks=[(float(r['value']),float(r['coordinate_pt'])) for r in csvs('optical_ticks',True) if r['axis']=='h']
x0=sum(x for x,y in ticks)/len(ticks)
y0=sum(y for x,y in ticks)/len(ticks)
slope=sum((x-x0)*(y-y0) for x,y in ticks)/sum((x-x0)**2 for x,y in ticks)
hours=[x0+(float(r['x_pt'])-y0)/slope for r in csvs('optical_bins',True)]
days=[int((v-min(hours))/24) for v in hours]
counts=[days.count(i) for i in range(180)]
plotL=L+33;plotR=B-10; dx=(plotR-plotL)/180
text(L,201,'Число точек в каждые 24 часа от первой метки',8.8,'B',mid)
for n in (0,12,24,36,48):
 y=320-n*2.16
 ln(plotL,y,plotR,y)
 text(plotL-7,y+3,str(n),8.4,'R',mid,'r')
for i,n in enumerate(counts):
 rect(plotL+i*dx,320-2.16*n,dx*.81,n*2.16,teal)
for i in range(0,181,30):
 x=plotL+i*dx
 ln(x,320,x,323,mid)
 text(x,335,str(i),8.6,'R',mid,'c')
text((plotL+plotR)/2,350,'Сутки с начала опубликованного ряда',8.6,'R',mid,'c')
legendtext(375,'Восстановлены 2 426 точек по рис. 2а Sanner и соавторов. Длина ряда с перерывами 179,56 суток. Первичные отсчёты внутри получасовых интервалов неизвестны. Границы суток на графике выбраны для наглядности.')
sec(427,'Как отделяли звёздные сутки от солнечных')
para(449,'Вместе оценили постоянный сдвиг, линейный дрейф и четыре периодических колебания. Каждая амплитуда объединяет синус и косинус. Две звёздные гармоники проверяли совместно.')
a=csvs('optical_fit')[:4]
table(487,['Компонента','Период','Амплитуда, мГц','Доля частоты × 10¹⁸'],
 [[title,period,ru(r['amplitude_mHz'],3),ru(r['fractional_1e18'],2)] for r,title,period in zip(a,
 ['Солнечная','Удвоенная солнечная','Звёздная','Удвоенная звёздная'],['24 ч','12 ч','23 ч 56 мин 04 с','11 ч 58 мин 02 с'])],
 [9,241,370,498],22,2)
legendtext(619,'Без солнечной компоненты модель может принять за звёздный сигнал от 77 до 79% амплитуды чистой суточной волны. Это результат подстановки искусственного сигнала в фактические даты наблюдений.')
note(664,'Основной тест дал p = 0,1741','Взяты 95 непустых суточных блоков и 9 999 повторов со случайной сменой знака остатков. Одна разбивка по трое суток даёт p = 0,0233. При сдвиге её границ на 12 часов получаем 0,0549, на 36 часов — 0,4006. Устойчивых оснований заявить об обнаружении нет.',90)
src(782,'Данные PTB, оцифровка, проверка шума и варианты разбиения  /  OPTICAL.md','OPTICAL.md')
c.showPage()

top(2,'16     /     ПРОВЕРЯЕМАЯ МОДЕЛЬ','Если в пространстве выделены три оси')
para(107,'Предположим, что частота одного иона сдвигается одинаково при повороте на 90° вокруг любой из трёх осей куба. Для проверки выберем простейший угловой закон с этой симметрией.')
rect(L,150,A,65,pale)
text(L+14,175,'δν = g (',13,'D',teal)
for j,axis in enumerate('xyz'):
 x=L+69+j*41
 text(x,175,'n',13,'D',teal)
 text(x+8,179,axis,8,'D',teal)
 text(x+9,168,'4',8,'D',teal)
 text(x+22,175,'+' if j<2 else '− 3/5)',13,'D',teal)
text(L+14,200,'n — направление оси одних часов в координатах куба. Коэффициент g измеряется в мГц.',9.6)
para(243,'Вращение Земли даёт до четырёх волн за звёздные сутки. В двух старших гармониках нет вклада от простой квадратичной зависимости частоты от направления. Первые две гармоники оставили свободными. Сравнивали разность частот двух часов.')
sec(313,'Может ли поворот куба скрыть оба сигнала?')
gain=csvs('cubic_gain')[1]
aa,bb=map(float,[gain['A'],gain['B']])
theta_max=math.degrees(math.acos(1/math.sqrt(3)))
curves=[[],[],[]]
for i in range(151):
 t=theta_max*i/150
 v=math.sin(math.radians(t))**2/2
 w=1-2*v
 S=v*v+2*v*w;P=v*v*w
 g3=math.sqrt(max(0,aa*(S-4*S*S+27*P)))
 g4=math.sqrt(max(0,bb*(4-8*S+4*S*S-48*P)))
 for pts,val in zip(curves,[g3,g4,math.hypot(g3,g4)]):pts.append((t,val))
panel(361,125,[0,theta_max],[0,.27],[0,10,20,30,40,50,54.7],[0,.05,.1,.15,.2,.25],
 ['Амплитуда в долях |g|','Угол земной оси с ребром куба при движении к пространственной диагонали, градусы'],
 [('Третья',teal,curves[0],False),('Четвёртая',rust,curves[1],False),('Общая норма',nav,curves[2],False)],2)
legendtext(544,'Показана одна дуга ориентаций. Аналитически для любого поворота общая норма лежит между 0,1400 и 0,2525 от |g| при полном получасовом усреднении. Вдоль ребра исчезает третья гармоника, вдоль диагонали куба — четвёртая.')
sec(608,'Что дают показания часов')
para(631,'Оценки амплитуд равны 1,260 и 1,046 мГц. Совместный тест четырёх коэффициентов дал p = 0,4425. Смена границ и длины блоков даёт диапазон от 0,4145 до 0,6229.')
note(678,'Условная верхняя граница для |g| равна 31,33 мГц','К норме двух амплитуд 1,637 мГц добавляем радиус 2,749 мГц, охватывающий номинальный 95%-й эллипсоид Вальда. Делим сумму на минимальную чувствительность 0,1400. На следующей странице показано, как эта оценка зависит от сезонных помех.',86)
src(783,'Вывод для произвольной ориентации и проверка 2 051 направления  /  CUBIC.md','CUBIC.md')
c.showPage()
top(3,'16     /     СЕЗОННЫЕ ПОМЕХИ','Как получить ложный звёздный сигнал')
para(107,'Средние звёздные сутки короче солнечных на 3 минуты 56 секунд. За год разница накапливается примерно до одного оборота. Если суточная волна усиливается летом и ослабевает зимой, возникают две дополнительные частоты. Верхняя может точно совпасть со звёздной.')
sec(182,'Пример с искусственной суточной волной')
text(L,205,'Амплитуда исходного колебания 150 пс, годовая модуляция ±28 пс',9,'B',mid)
def spectrum():
 x0=L+22
 for k,(t,v,z) in enumerate([('1/сут − 1/год',14,mid),('Солнечные сутки',150,nav),('1/сут + 1/год (звёздная)',14,teal)]):
  x=x0+75+k*158
  l=328-v*.62
  rect(x-10,l,20,328-l,z)
  text(x,l-7,str(v)+' пс',9.7,'B',z,'c')
  text(x,345,t,8.6,'B',z,'c')
 ln(L,328,B,328,mid)
spectrum()
legendtext(375,'Две боковые волны имеют амплитуды по 14 пс. Если свободно менять и фазу, и амплитуду суточной волны, равенство боковых амплитуд уже не обязательно. Более длинный ряд сам по себе эту неоднозначность не снимает.')
sec(438,'Что меняется в реальном ряду PTB')
para(459,'Повторяем расчёт по тем же точкам. Последовательно разрешаем сезонное изменение амплитуды и фазы каждой из четырёх солнечных гармоник. В последнем столбце приведена номинальная 95%-я верхняя граница для пробной модели при получасовом окне.')
season=csvs('seasonal')
table(507,['Сезонная поправка','Параметров','Радиус, мГц','Предел |g|, мГц'],
 [[label,r['parameters'],ru(r['radius95_mHz'],3),ru(r['g95_box30_mHz'])] for r,label in zip(season,
 ['Нет','Годовая','Годовая и полугодовая'])],
 [9,274,382,498],23,2)
legendtext(622,'Предел слабеет в 7,34 раза. Увеличивается неопределённость оценки. Из этих чисел нельзя заключить, что сезонное воздействие такой величины действительно было в лаборатории.')
note(666,'Когда общей границы больше нет','Если разрешить ещё и три цикла в год, третья звёздная гармоника полностью смешивается с помехой. Вдоль пространственной диагонали куба четвёртая исчезает. В этом случае по двум старшим гармоникам ограничить |g| для всех ориентаций невозможно.',90)
src(783,'Модель сезонных колебаний, проверка ранга и три пересчёта  /  SEASONAL.md','SEASONAL.md')
c.showPage()

top(4,'16     /     КОНТРОЛЬНЫЕ ПРИБОРЫ','Сохраняется ли фаза через три года?')
para(107,'Архив BIPM позволяет вычесть друг из друга два способа сравнения одних и тех же часов. Общий сдвиг часов при одинаковой передаче сокращается. Остаётся разность каналов. Проверяем, повторяется ли в ней суточное колебание с фазой, выбранной по первым трём годам.')
sec(179,'Спутниковая передача времени с 2020 по 2025 год')
para(202,'Из 80 906 записей после устранения повторов и отбора по покрытию суток осталось 75 675. По выпускам 2020–2022 годов фиксируем фазу для каждой трассы. На данных 2023–2025 годов измеряем составляющую с той же фазой. Все числа в таблице даны в пикосекундах.')
links=[r for r in csvs('link_test') if r['channel']=='delta'][::-1]
solar={r['route']:r['projection_ps'] for r in csvs('link_sensitivity') if r['channel']=='delta' and r['line']=='S1'}
table(257,['Трасса','Солн. проекция','Звёздн. проекция','Её ошибка','Нижняя граница'],
 [[lab,ru(solar[r['route']]),ru(r['projection']),ru(r['se']),ru(r['lower']).replace('-','−')] for r,lab in zip(links,['OP–PTB','NPL–PTB','NIST–PTB'])],
 [9,180,299,383,498],23)
legendtext(372,'Чтобы засчитать повторение звёздной составляющей, нижняя граница должна быть выше нуля. Учтены 35 месячных выпусков и три сравнения. Ни одна трасса критерия не прошла. Для солнечной составляющей такая же проверка даёт положительные нижние границы на всех трассах.')
src(420,'Реестр 213 файлов, альтернативные варианты и оценка ошибок  /  LINKS.md','LINKS.md')
sec(460,'Кольцевой лазер и вращающиеся резонаторы')
v=[100*float(r['relative_residual']) for r in csvs('interf_control') if (r['archive'],r['days'],r['model'],r['channel'])==('G22','7','joint','model') and r['line'] in ['K1','K2']]
para(483,'В лазерном гироскопе Веттцелля виден сильный звёздный ритм. В данных 2022–2023 годов после вычитания геофизической модели от амплитуд первой и второй гармоник остаётся '+ru(v[0])+'% и '+ru(v[1])+'%. Это отношения амплитуд в одной серии. Они не дают верхнего предела для часов.')
src(537,'Проверка по 952 точкам, более раннему ряду и приливным линиям  /  INTERF.md','INTERF.md')
para(568,'Для резонаторов в Берлине восстановлены 2 039 оценок из опубликованных графиков. В оптической серии результат зависит от расхождения подписей на двух рисунках. В микроволновой серии точное сводное число авторов по графику воспроизвести не удалось.')
src(622,'Проверка фазовых соглашений и чувствительности к группировке  /  CAVITY.md','CAVITY.md')
note(660,'Какой опыт лучше разделит причины','Полезно поворачивать ось квантования по заданному расписанию, менять скорость поворота и параллельно записывать температуру, поля и контрольный канал. Так можно проверить прогноз по новой ориентации. В этих архивах нет способа определить шаг решётки или выбрать интерпретацию измерения.',102)
link(783,'Материалы выпуска, ссылки на эксперименты и исходный код  /  QuantumZirak',base)
c.showPage()
c.save()
