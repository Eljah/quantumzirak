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
c=canvas.Canvas('reports/echo-time.pdf',pagesize=A4)
c.setTitle('Есть ли память у квантовых измерений?');c.setAuthor('Ретроспективный анализ • 16.12.2026')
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
 text(B,817,f'0{n}   /   03',8.5,'B',nav,'r')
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
 return list(csv.DictReader(open('echo-time/'+('data' if raw else 'results')+'/'+name+'.csv')))
def ru(v,nd=2):
 return f'{float(v):,.{nd}f}'.replace(',',' ').replace('.',',')
base='https://github.com/Eljah/quantumzirak/tree/main/echo-time'
def axis(x,y,w,h,low,high,ticks,labels):
 for k,t in zip(ticks,labels):
  yy=y+h-(k-low)/(high-low)*h;ln(x,yy,x+w,yy,mid if k==0 else line,.65)
  text(x-8,yy+3,t,8.6,'R',mid,'r')
def point(x,y,color,r=3):
 c.setFillColor(col(color));c.circle(x,H-y,r,stroke=0,fill=1)
top(1,'06    /    ЛАЗЕРНЫЙ ГЕНЕРАТОР','Повторяется ли предыдущий бит?')
para(108,'У лазерного генератора VCSEL нашли слабую связь соседних битов. Она повторилась на другом участке той же записи. После штатной обработки тех же данных убедительной связи уже нет. Эти наблюдения сами по себе не раскрывают, на каком этапе возникает зависимость.',10.4,15.5)
sec(178,'Как проверили результат')
para(200,'В каждом импульсе сравнивают две поляризации лазера и получают 0 или 1. Сначала мы проверили начало и конец архива. Затем на отдельном участке посчитали, как часто следующий бит совпадает с предыдущим. Прогноз учитывает местный избыток нулей или единиц.',10.1,15)
text(L,268,'Избыток повторов над прогнозом, процентные пункты',11,'B')
text(L,286,'Точки показывают оценки, линии — приближённые 95%-е интервалы по блокам.',9.3,'R',mid)
values=csvs('confirm')[:2];x0=L+121;w=A-142
fx=lambda v:x0+(v+.10)*w/.35
for j in range(-2,6):
 v=j*.05
 ln(fx(v),306,fx(v),394,mid if j==0 else line,1 if j==0 else .55)
 text(fx(v),408,ru(v),8.5,'R',mid,'c')
for i,(r,s,co) in enumerate(zip(values,['До обработки','После обработки'],[rust,teal])):
 y=330+i*43;x=float(r['excess'])*100;err=float(r['se'])*196
 text(L,y+3,s,9.8,'B',co)
 ln(fx(x-err),y,fx(x+err),y,co,2)
 for end in (x-err,x+err):ln(fx(end),y-4,fx(end),y+4,co,1.1)
 point(fx(x),y,co,3.6)
 text(fx(x),y-12,('+' if x>0 else '')+ru(x,3),9.5,'B',co,'c')
rows=[[s,ru(r['bits'],0),ru(100*float(r['observed_rate']),4)+'%',ru(100*float(r['expected_rate']),4)+'%'] for r,s in zip(values,['До коррекции','После коррекции'])]
table(435,['Поток','Битов','Повторилось','Ожидалось'],rows,[12,214,355,494],25)
para(534,'Линейный корректор BCH преобразует каждые 1 023 входных бита в 1 003 выходных. Мы воспроизвели все 8 216 576 битов на проверочном участке без единого расхождения. Поэтому можно сопоставить непосредственно вход и выход одного алгоритма.',10.1,15)
rect(L,594,A,104,'#E3F3EF')
text(L+13,619,'Около 19 дополнительных повторов на 10 000 соседних пар',11.4,'B',teal)
para(642,'В необработанной записи избыток составил 0,186 процентного пункта. После обработки оценка равна −0,019 пункта, интервал включает ноль. Авторы уже сообщали об отклонениях сырых данных от независимости. Здесь уточнён размер эффекта на выбранных фрагментах.',9.65,14,A-26,L+13)
para(724,'Устранение заметного повтора ещё не доказывает полной независимости. Для переноса вывода на другие физические системы нужны сопоставимые результаты на других приборах.',9.9,15)
link(767,'Crespo и соавторы   /   описание лазера и корректора BCH','https://doi.org/10.1088/2632-2153/ad56fb')
link(783,'Архив эксперимента   /   Zenodo 13846698','https://doi.org/10.5281/zenodo.13846698')
c.showPage()
top(2,'06    /    ОПЫТЫ БЕЛЛА И ФОТОНЫ','Где искать повторное использование исхода')
para(110,'В опытах Белла две стороны наблюдают общее квантовое состояние. Сильная связь их результатов в одном испытании ожидаема. Для проверки памяти мы сравниваем разные испытания.',10.6,15.5)
sec(168,'ETH Zürich   /   сверхпроводящие кубиты')
para(190,'В 1 048 576 строках архива выбрали соседние пары с одинаковыми настройками на обеих сторонах в пределах одного блока. Сравнили число полных повторов двух исходов с прогнозом при случайном перемешивании в тех же условиях.',10,15)
rect(L,244,A,63,pale)
for x,t,s in [(L+12,'261 963','подходящие пары'),(L+178,'83 560','полных повторов'),(L+341,'83 214','ожидалось в среднем')]:
 text(x,272,t,16,'B',teal);text(x,292,s,9.2,'R',mid)
para(330,'Убедительного избытка нет. Для модели буквального копирования пары приближённая верхняя граница при задержке в одну строку составляет 0,55% с учётом 12 проверок. У строк нет индивидуальных меток времени. Результат относится к порядку в файле.',9.95,15)
sec(398,'NIST   /   106 971 136 фотонных испытаний')
para(420,'Из анализа исключены интервалы с отмеченными сбоями синхронизации и примыкающие блоки. Частоты срабатываний оценены отдельно для каждого блока из 4 096 испытаний.',10,15)
table(455,['Что сравнили','Совпадения','При перемешивании'],[['В одном испытании','38 276','238,08'],['Сначала X, в следующем испытании Y','228','228,73'],['Сначала Y, в следующем испытании X','231','228,73']],[11,328,496],23)
para(570,'При нулевой задержке перемешивается одна сторона. При ненулевой перемешиваются целые испытания. Все 48 проверок с задержкой согласуются с отсутствием измеримого эффекта после поправки на перебор.',9.45,14,cl=mid)
sec(638,'Penn   /   есть ли общая частота?')
para(660,'У 20,7 млн фотонных событий есть физические метки времени. Поиск на 940 частотах от 30 до 499,5 Гц дал максимум 320 Гц в первой записи. Он не повторился в остальных четырёх. Для общего максимума 237,5 Гц скорректированное p = 0,590. Все пять записей сделаны на одной установке.',9.95,14.6)
link(745,'Storz и соавторы   /   ETH Zürich, 2023','https://doi.org/10.3929/ethz-b-000624026')
link(763,'Shalm и соавторы   /   NIST, 2015','https://doi.org/10.1103/PhysRevLett.115.250402')
link(781,'Penn Quantum Engineering Lab   /   фотонная корреляционная спектроскопия','https://doi.org/10.1103/PRXQuantum.4.010202')
c.showPage()
top(3,'06    /    КВАНТОВЫЕ ПРОЦЕССОРЫ','Как дрейф создаёт видимость памяти')
para(110,'В открытой коллекции результатов IBM Quantum десять разных заданий содержат 46 000 слов по 32 бита. На устройстве Fez один разряд заметно менял поведение по ходу задания. Разряд 17 обозначает позицию в слове. Привязка к физическому кубиту не сохранена.',10.1,15)
sec(175,'Доля единиц в разряде 17 по ходу задания Fez')
text(L,195,'Десять последовательных групп по 1 000 запусков, 14 апреля 2026 года',9.3,'R',mid)
q=next(r for r in csvs('ibm_drift') if r['job']=='d7fiv8d6agrc738iohcg' and r['bit']=='17')
vals=[float(q['ones'+str(j)])/10 for j in range(1,11)]
axis(L+37,222,A-52,132,0,40,[0,10,20,30,40],['0%','10%','20%','30%','40%'])
pts=[(L+48+i*(A-76)/9,354-v*3.3) for i,v in enumerate(vals)]
for p,q in zip(pts,pts[1:]):ln(*p,*q,teal,1.9)
for i,((x,y),v) in enumerate(zip(pts,vals)):
 point(x,y,teal);text(x,y-10,ru(v,1),8.7,'B',teal,'c');text(x,370,str(i+1),8.9,'R',mid,'c')
para(398,'На задержке в шесть запусков корреляция на одних и тех же 4 800 непересекающихся парах уменьшилась с 0,117 до 0,035 после учёта местных частот. После поправки на перебор она незначима. Среди 4 960 одновременных сравнений разрядов значимых связей также нет.',9.9,14.6)
sec(466,'Что меняется при параллельном запуске')
para(487,'В трёх публикациях сопоставлены оценки ошибок одних и тех же кубитов, измеренных по отдельности и вместе. Показатели разных протоколов следует сравнивать в пределах строки.',9.9,14.5)
rows=[]
for s,r in zip(['Gambetta, образец a','Gambetta, образец b','Устройство с 4 кубитами','Oxford, группы по четыре'],csvs('parallel')):
 rows.append([s,ru(float(r['mean_separate'])*100,5)+'%',ru(float(r['mean_joint'])*100,5)+'%',r['increased']+' из '+r['n_qubits']])
table(522,['Установка','По одному','Параллельно','Рост ошибки'],rows,[11,269,393,496],22)
rect(L,654,A,88,'#E3F3EF')
text(L+12,678,'Общего признака вычислительного предела не найдено',11.4,'B',teal)
para(700,'Влияние соседних операций различается от чипа к чипу. В этих данных нет эксперимента, где в одной лаборатории независимо меняли бы нагрузку и синхронно отслеживали результат в другой. Гипотеза о таком влиянии остаётся непроверенной.',9.65,14,A-24,L+12)
link(766,'Таблицы, первоисточники и расчёты Java   /   Eljah/quantumzirak · echo-time',base)
link(783,'Данные IBM   /   архив Alexander Bone, копия с контрольными суммами',base+'/data/ibm')
c.showPage();c.save()
