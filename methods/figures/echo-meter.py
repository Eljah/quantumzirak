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
c=canvas.Canvas('reports/echo-meter.pdf',pagesize=A4)
c.setTitle('Как измерение действует на соседний кубит');c.setAuthor('Ретроспективный анализ • 16.12.2026')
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
 text(L,817,'16 декабря 2026 г.     /     Повторный анализ аппаратных экспериментов',8.3,'R',mid)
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
 return list(csv.DictReader(open('echo-meter/'+('data' if raw else 'results')+'/'+name+'.csv')))
def ru(v,nd=2):
 return f'{float(v):,.{nd}f}'.replace(',',' ').replace('.',',')
base='https://github.com/Eljah/quantumzirak/tree/main/echo-meter'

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

def curve(row):
 a,b,d=[float(row[k]) for k in (('mean' if 'mean' in row else 'offset'),'cos','sin')]
 return [(u,100*(a+b*math.cos(math.radians(u))+d*math.sin(math.radians(u)))) for u in range(361)]
def scatter(y,h,xmax,ys,points,cl):
 for x,p in points:dot(L+36+(A-46)*x/xmax,y+h-h*(p-ys[0])/(ys[1]-ys[0]),2.25,cl)
def val(r,k):return ru(100*float(r[k]))
def printsign(r,k):return ('+' if float(r[k])>0 else '')+ru(r[k],3).replace('-','−')
ticks=[0,60,120,180,240,300,360]
top(1,'14     /     ИОНЫ','Что остаётся у соседнего кубита')
para(110,'Мы проверили, стирает ли измерение одного кубита фазу у всех остальных. Если стирает полностью и фазу не создают заново, то изменение угла последнего импульса ничего не даст. В эксперименте с ионами иттербия видна почти полная интерференционная волна.')
ions=csvs('ion_fit')
imodes=[('Пауза',teal),('Чтение',rust),('Чтение с эхом',mid)]
panel(207,173,(0,360),(-2,102),ticks,[0,25,50,75,100],('Вероятность единицы, %','Фаза анализирующего импульса, градусы'),[(nm,cl,curve(r),False) for (nm,cl),r in zip(imodes,ions)],0)
ir=csvs('ion_fitted')
for (_,cl),r in zip(imodes,ions):
 scatter(207,173,360,(-2,102),[(180*float(v['phase_pi']),100*float(v['p1'])) for v in ir if v['mode']==r['mode']],cl)
legendtext(436,'Точки восстановлены по рис. 6 Галстяна, Заливако и Колачевского. Линии показывают подгонку по всем 20 углам каждого режима. Вместо чтения в контрольном опыте выдерживали паузу 350 мкс.')
sec(495,'Что видно при одном и том же угле 56,84°')
delta=['0,000']+[printsign(r,'delta_phase_rad') for r in csvs('ion_comparison')[:2]]
one=[v for v in ir if v['index']=='3']
table(512,['Режим','Частота единицы','Контраст','Сдвиг фазы, рад'],[[nm,val(v,'p1')+'%',val(r,'contrast')+'%',shift] for (nm,cl),r,v,shift in zip(imodes,ions,one,delta)],[9,257,363,498],23,1)
legendtext(626,'Угол выбран для иллюстрации после просмотра графика. Контраст равен разности максимума и минимума всей подогнанной кривой. Приближённый 95%-й интервал для разницы контраста между паузой и чтением простирается от −1,32 до +4,60 процентного пункта.')
note(683,'Почему частота выросла на 43,78 процентного пункта','При чтении другого иона волна сдвинулась почти на радиан. Два компенсирующих импульса вернули максимум почти на прежнее место. Убедительного увеличения контраста от этих импульсов не видно.',84)
src(785,'Первичная публикация, оцифровка всех 60 точек и интервалы оценок  /  ION.md','ION.md')
c.showPage()

top(2,'14     /     АТОМЫ И РЕЗОНАТОРЫ','Кого действительно измерили')
para(110,'В массиве нейтральных атомов иттербия одну группу защитили от света, а у другой прочли состояние. На одной установке получили две разные кривые. У измеренных атомов осталось около нуля контраста. У защищённых хорошо видна зависимость от фазы.')
modes=[('yb_hidden','Защита без чтения',mid),('yb_read','Защищённые',teal),('yb_ancilla','Измеренные',rust)]
atom={r['series']:r for r in csvs('atom_fits') if r['method']=='bars'}
panel(205,146,(0,360),(-3,103),ticks,[0,25,50,75,100],('Вероятность, %','Фаза анализирующего импульса, градусы'),[(name,cl,curve(atom[k]),False) for k,name,cl in modes],0)
for k,name,cl in modes:
 scatter(205,146,360,(-3,103),[(math.degrees(float(v['phi_rad'])),100*float(v['probability'])) for v in csvs('atom_ramsey',True) if v['series']==k],cl)
legendtext(402,'Norcia и соавторы, рис. 2b. Точки взяты с опубликованного графика и описывают атомы, оставшиеся к концу опыта. Сравниваем размах с учётом сдвига максимума по горизонтали.')
table(442,['Группа атомов иттербия','Контраст','97,5%-й интервал модели'],[[lab,val(atom[k],'contrast')+'%',val(atom[k],'lo')+' – '+val(atom[k],'hi')+'%'] for (k,nm,cl),lab in zip(modes,['Защита включена, чтения нет','Защищённые при чтении других','Атомы, которые прочитали'])],[9,303,498],22,1)
legendtext(548,'Интервалы по опубликованным погрешностям без обрезки сверху. Неизвестные корреляции между точками могут менять их ширину. Результат не охватывает потерянные атомы.')
sec(595,'Как меняется эффект с условиями опыта')
para(619,'В опыте Lee и соавторов последовательно читали четыре атома рубидия. У пятого контраст составлял 87,43% в контроле, 86,50% с сильной защитой и 55,19% со слабой. Менялась также отстройка света, поэтому нельзя выделить вклад одной только защиты.',10.1,14)
note(676,'Отдельный контроль на сверхпроводящих кубитах','В ETH Zürich меняли амплитуду импульса на Q3. На Q7 осталось 97,91% исходного контраста при номинальной амплитуде. В этой проверке менялась сила зондирования. Саму регистрацию результата отдельно не включали и не выключали.',84)
src(782,'Разбор атомных опытов  /  ATOM.md','ATOM.md')
link(782+12,'Сканирование амплитуды импульса  /  TRANS.md',base.replace('tree','blob')+'/TRANS.md')
c.showPage()

top(3,'14     /     ПОВТОРНЫЕ ИЗМЕРЕНИЯ','Что меняется после семи считываний')
para(110,'На IBM Peekskill после каждого случайного поворота либо считывали пять вспомогательных кубитов, либо выдерживали паузу. В конце повороты обращали и считали долю возвратов соседей в ноль. Сравниваем 24 сочетания кубита и конфигурации по графикам Govia и соавторов.')
ib=csvs('ibm_lengths')
tab=[[r['N'],val(r,'median_read')+'%',ru(r['median_read_minus_idle_pp']).replace('-','−'),val(r,'full_ideal')+'%'] for r in ib if int(r['N']) in [1,3,7,15,33,48,150]]
table(177,['Тактов','Возврат, медиана','Чтение − пауза, п. п.','Полное стирание'],tab,[9,196,357,498],22,2)
legendtext(374,'В третьем столбце приведена медиана парных разностей. В последнем стоит прогноз для идеальной схемы, если после каждого параллельного чтения полностью исчезают недиагональные элементы в базисе Z. Уже после семи тактов все 24 средних превышают 85%.')
sec(440,'Что можно сказать о редких событиях')
para(463,'Пусть вероятность полного стирания одинакова на каждом такте, события независимы во времени, а остальные ошибки только понижают возврат. По 336 точкам получаем условную верхнюю границу с совместным покрытием не менее 95%. Она зависит от того, как сгруппированы 40 случайных последовательностей.',10,14)
table(525,['Независимые блоки','Без смещения','При допуске +2 п. п.'],[['40 по одной последовательности','5,36%','6,14%'],['20 по две','24,70%','32,01%'],['10 по четыре','Нет ограничения','Нет ограничения']],[9,324,498],22)
legendtext(633,'Из 1 530 опубликованных средних нельзя восстановить связь между последовательностями. Все три строки показывают расчётные сценарии. Фактическое число независимых блоков неизвестно.')
note(680,'Quantinuum. Совместные ошибки в одном запуске','Среди 94 800 запусков с чтением встретилось 309 пар ошибок при ожидании 276,13. После поправки на восемь проверок p = 0,168. Ещё 25 200 запусков прошли без чтения. Эти записи нечувствительны к чистой потере фазы.',84)
src(782,'Сравнение с паузой  /  IBM.md','IBM.md')
link(794,'Перестановки и контрольные данные  /  RAW.md',base.replace('tree','blob')+'/RAW.md')
c.showPage()

top(4,'14     /     ПРОГНОЗ ДЛЯ 18 КУБИТОВ','Как различить поворот и стирание')
para(110,'В схеме выпуска 13 после первого слоя измеряем кубит 11 или делаем паузу. Перед вторым слоем меняем фазу на кубите 14. Подсчитываем все единицы на 14 независимо от ответа на 11. Здесь показан расчёт при десяти возбуждениях. Точных аппаратных данных для этой схемы пока нет.')
ps=[r for r in csvs('phase_scan') if r['Q']=='10']
lines=[('local','Без влияния',teal),('rotation','Поворот',rust),('full','Стирание',mid)]
panel(208,142,(0,360),(45,51),[0,90,180,270,360],list(range(45,52)),('Вероятность единицы на кубите 14, %','Добавленный поворот, градусы'),[(nm,cl,[(int(r['phase_degrees']),100*float(r[k])) for r in ps],False) for k,nm,cl in lines],0)
for k,nm,cl in lines:
 scatter(208,142,360,(45,51),[(int(r['phase_degrees']),100*float(r[k])) for r in ps if int(r['phase_degrees'])%90==0 and int(r['phase_degrees'])<360],cl)
table(402,['Угол','Без влияния','Поворот на 1,071 рад','Полное стирание'],[[r['phase_degrees']+'°']+[val(r,k)+'%' for k,_,_ in lines] for r in ps if int(r['phase_degrees']) in [0,90,180,270]],[9,180,353,498],22,1)
legendtext(532,'При 0° два механизма дают один ответ. При 90° разница составляет 2,60 п. п. Сравнение двух пар противоположных углов позволяет найти размах даже при неизвестном сдвиге максимума.')
sec(591,'Сколько нужно запусков')
para(613,'Берём по 3 000 запусков на каждый угол с чтением и без него, всего 24 000. При исходном размахе вероятность обнаружить неплоскую кривую с чтением составляет 92–96% по сетке сдвигов. При половинном размахе она падает до 36–42%. Расчёт предполагает независимые запуски. Риск ложного обнаружения не выше 5%.',9.9,14)
note(681,'Что это говорит о гипотезе общей «сетки»','На изученных установках защищённые кубиты сохраняют фазовую информацию. Это противоречит обязательному полному стиранию фазы при каждом чтении без её повторного создания. Выбрать интерпретацию с теми же вероятностями по этим данным нельзя.',84)
src(786,'Точные вероятности, критерий и ограничения протокола  /  PHASE.md','PHASE.md')
c.showPage()
c.save()
