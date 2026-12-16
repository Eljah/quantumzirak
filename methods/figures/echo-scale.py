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
c=canvas.Canvas('reports/echo-scale.pdf',pagesize=A4)
c.setTitle('Как растёт цена восстановления информации');c.setAuthor('Ретроспективный анализ • 16.12.2026')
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
 return list(csv.DictReader(open('echo-scale/'+('data' if raw else 'results')+'/'+name+'.csv')))
def ru(v,nd=2):
 return f'{float(v):,.{nd}f}'.replace(',',' ').replace('.',',')
base='https://github.com/Eljah/quantumzirak/tree/main/echo-scale'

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
def fmt(v):return ru(v,0)
top(1,'12     /     РАЗМЕР СИСТЕМЫ','Как растёт цена восстановления?')
para(112,'Экспоненциальный рост означал бы, что каждое одинаковое увеличение системы умножает затраты на один и тот же коэффициент. Проверяем, в каких опытах есть основания так считать и что именно в них стоило дороже.')
note(171,'По числу физических кубитов ответ остаётся открытым','В ионном опыте есть три размера. В более длинной численной серии меняются затраты на обучение декодера. В записях Willow проверяется время работы готовой программы. Эти величины нельзя складывать или подменять одну другой.',88)
sec(292,'Сколько запусков нужно для одной принятой записи')
para(316,'На ионном процессоре H1-1 готовили один из двух возможных зарядов цепочки. По слабым измерениям алгоритм угадывал, какой заряд был задан. Для сильнейшего из исследованных режимов точность на оставленных записях превышала 90%.',10,14)
ions=csvs('sizes_ions')
table(376,['Ионы системы','Принято','Запусков на запись','Считываний на запись'],
      [(r['L'],ru(100*float(r['retained']),1)+'%',ru(r['attempts_per_retained']),ru(r['readouts_per_retained'],1)) for r in ions],[9,187,338,A-9],25)
sec(511,'Почему число считываний выросло в 13,9 раза')
for i,r in enumerate(ions):
 y=547+i*30;v=float(r['readouts_per_retained']);x=L+92
 text(L,y+3,r['L']+' ионов',9.6,'B',mid)
 rect(x,y-7,338*v/300,14,'#A7D7D2')
 rect(x,y-7,338*int(r['weak_readouts'])/300,14,teal)
 text(x+338*v/300+8,y+3,ru(v,1),9.5,'B',nav)
for x,cl,s in [(L,teal,'Один запуск'),(L+153,'#A7D7D2','Дополнительные считывания из-за отбора')]:
 rect(x,633,12,8,cl);text(x+18,640,s,8.7,'R',mid)
para(675,'Сама запись удлинилась в 5,44 раза. Отбор добавил множитель 2,55. Время выполнения декодера в этих числах не измерялось. При отбраковке использовалось знание правильного заряда, поэтому готовый способ распознавания неизвестного входа из них не следует.',10,14)
legendtext(747,'В число системных ионов не включены вспомогательные. С размером росло и число слоёв.')
src(776,'Agrawal и соавторы, Phys. Rev. X (2024)   /   Рис. 2a и таблица I','SIZES.md')
c.showPage()

top(2,'12     /     ЧИСЛЕННАЯ МОДЕЛЬ','Откуда взялись 4,62 млн примеров')
para(111,'В отдельной компьютерной модели того же исследования обучали сеть угадывать заряд. Цель — приблизиться к точности эталона со среднеквадратичным расхождением до одного процентного пункта. Это не означает 99% правильных ответов.')
sec(179,'Три продолжения одной кривой для 18 кубитов')
para(204,'На графике пять опубликованных точек для сети шириной 512. Бюджет обучения при каждом шаге удваивается. Правее вертикали показаны только прогнозы.',10,14)
y0,y1=279,447;x0,x1=L+34,B-14
def X(v):return x0+(x1-x0)*v/10
def Y(v):return y1-(y1-y0)*v/6
rect(X(4),y0,X(10)-X(4),y1-y0,pale)
text(L,y0-20,'Расхождение, п. п.',8.7,'B',mid)
for i in range(7):
 ln(x0,Y(i),x1,Y(i));text(x0-9,Y(i)+3,str(i),8.5,'R',mid,'r')
for i in [0,2,4,5,6,7,8,9,10]:
 ln(X(i),y1,X(i),y1+4,mid);text(X(i),y1+16,ru(2.5*2**i,1 if i==0 else 0),8.1,'R',mid,'c')
text((x0+x1)/2,y1+34,'Обучающие примеры, тыс.   /   логарифмическая шкала',8.6,'R',mid,'c')
ln(X(4),y0,X(4),y1,mid,.75,[3,3]);ln(x0,Y(1),x1,Y(1),rust,.7,[3,3])
text(X(4)+8,y0+15,'Прогноз',8.5,'B',mid)
fits=[r for r in csvs('cost_floor') if r['L']=='18' and r['hidden']=='512' and r['train_n']=='5']
def pred(r,k):return 100*math.sqrt(float(r['c'])+float(r['A'])*2**(-k*float(r['p'])))
for r,cl,x,t in zip(fits,[teal,rust,'#6553A1'],[L+150,L+253,L+364],['По логарифму','По исходной MSE','С остатком']):
 ln(x,y0-23,x+11,y0-23,cl,1.9);text(x+16,y0-20,t,8.1,'B',cl)
 for i in range(200):
  k=i/20;ln(X(k),Y(pred(r,k)),X(k+.05),Y(pred(r,k+.05)),cl,1.35)
for i,r in enumerate(t for t in csvs('sizes_grid') if t['L']=='18' and t['hidden']=='512'):
 dot(X(i),Y(float(r['rmse_pp'])),3,nav)
table(507,['Подгонка','На 320 тыс., п. п.','Бюджет до цели 1 п. п.'],
      [(name,ru(pred(r,7)),fmt(r['target_samples']) if r['target_samples']!='NA' else 'Цель недостижима') for r,name in zip(fits,['По логарифму MSE','По исходной MSE','С остаточной ошибкой'])],[9,304,A-9],23)
para(625,'Первая подгонка воспроизводит оценку статьи в 4,62 млн. Это в 115 раз больше наибольшего показанного бюджета. При разрешённом остатке модель даёт предельное расхождение 2,58 пункта. Такое плато ещё предстоит проверить.',9.9,14)
note(685,'Ближайшие данные не определяют далёкий прогноз','На 20 кривых третья модель в среднем лучше других предсказала точку 40 тыс. по предыдущим четырём. Для точки 20 тыс. по трём предыдущим она была худшей.',69)
src(776,'Рис. 2b    /    Методы подгонки, все 180 оценок и проверяемые прогнозы','FLOOR.md')
c.showPage()

top(3,'12     /     ПОВТОРНОЕ ДЕКОДИРОВАНИЕ','Время обработки записей Willow')
para(111,'Из архива извлечены две непересекающиеся выборки, всего 131 072 записи. На одном процессорном потоке повторно запущены обычное сопоставление MWPM и вариант Corr, учитывающий корреляции. Ответы совпали с опубликованными во всех проверенных случаях.')
sec(180,'Как меняется время при удлинении записи')
para(204,'Показан первый замер, расстояние кода 6. Усреднены медианы двух базисов. В каждом ряду число физических кубитов фиксировано. Для сравнения моделей использованы все четыре ряда отдельно.',9.8,14)
qq=csvs('cost_quality')
def series(field):
 lengths=sorted(set(int(r['detectors']) for r in qq if r['stratum'].startswith('t3')))
 return [(n,sum(float(t[field]) for t in qq if int(t['detectors'])==n and t['stratum'].startswith('t3'))/2) for n in lengths]
panel(292,142,(300,1850),(0,600),[344,552,760,968,1176,1384,1592,1800],range(0,601,100),
 ('Микросекунды процессора на запись','Число детекторов в записи'),[('MWPM',teal,series('MWPM_us'),True),('Corr',rust,series('Corr_us'),True)],0)
sec(499,'Какая модель лучше предсказывает две длинные записи')
legendtext(519,'Прогноз по первым шести длинам. Множитель ошибки равен единице при идеальном прогнозе.')
d={(r['method'],r['run'],r['model']):float(r['error_factor']) for r in csvs('cost_robust')}
table(542,['Модель','MWPM 1','MWPM 2','Corr 1','Corr 2'],[(name,)+tuple(ru(d[m,b,k],3) for m in ['MWPM','Corr'] for b in ['1','2']) for name,k in [('Экспонента','exp'),('Степенная','power'),('Прямая со сдвигом','linear'),('Прямая через ноль','origin')]],[9,221,315,411,A-9],21)
note(669,'Экономия 21–24% при смешанном правиле','Для каждой записи выбирали алгоритм по числу сработавших детекторов. Средняя точность оказалась ниже Corr на 0,435 пункта. В 31 из 32 схем отставание не превысило одного пункта. У обоих способов точность достигла 50% лишь в 12 схемах.',87)
src(778,'Shalby и соавторы, архив v1   /   Локальные замеры, план и прогнозы','COST.md')
c.showPage()

top(4,'12     /     РЕСУРСЫ НАБЛЮДАТЕЛЯ','Всегда ли нужно читать всю запись?')
para(111,'В опыте на 70 кубитах предсказывали скрытый бит. При плотности вентилей 0,5 ищем наименьшую проверенную размерность связи в модели MPS, при которой точность отстаёт от точного расчёта не более чем на один процентный пункт.')
sec(180,'Шесть ступеней допускают оба закона роста')
s18=csvs('truncation_thresholds')
def stair(rule):
 return [r['chi_min'] for r in s18 if r['rho']=='0.5' and r['tol_pp']=='1.00' and r['rule']==rule]
table(200,['Открыто битов','11','23','35','47','59','69'],[['Обработать все']+stair('raw'),['Взять не более 35']+stair('cap35')],[9,191,254,317,380,443,A-9],26,1)
para(303,'Когда доступно 69 битов, при размерности 32 обработка всех битов даёт 66,30% правильных ответов. Чтение первых 35 даёт 66,97%. Ориентир для 69 битов равен 67,71%. Ограничение выбрано после просмотра данных и требует переноса на новые схемы.',10,14)
para(364,'Проверенные размерности удваиваются с каждым шагом. В такой грубой сетке и степенная, и экспоненциальная зависимость приводят к одинаковому первому ряду таблицы.',9.8,14)
src(407,'Hoke и соавторы   /   Оцифровка S18, допустимые показатели роста и чувствительность','TRUNCATION.md')
sec(448,'Сколько остаётся ждать после последнего измерения')
para(471,'В другом эксперименте Google обрабатывали данные по мере поступления. На 100 точках от тысячи до миллиона циклов средняя конечная задержка составила 62,58 мкс.',9.9,14)
lat=csvs('realtime_durations')
def late(v):return [(int(r['group'])/3+3,float(r[v])) for r in lat]
panel(544,78,(3,6),(40,80),[3,4,5,6],[40,50,60,70,80],
      ('Задержка, мкс','Десятичный логарифм числа циклов'),[('Среднее',teal,late('mean_us'),True),('Медиана',rust,late('median_us'),True)],0)
note(673,'Разница между длительностью и суммарной работой','Почти постоянное ожидание в конце совместимо с большой работой во время измерений. Эти данные не определяют предел ресурсов вакуума и не позволяют выбрать интерпретацию квантовой механики.',84)
src(778,'Google Quantum AI   /   Показания с рис. 4d препринта и сравнение моделей задержки','REALTIME.md')
c.showPage();c.save()
