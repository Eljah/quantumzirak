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
c=canvas.Canvas('reports/echo-axis.pdf',pagesize=A4)
c.setTitle('Реверс магнитного поля и фаза прецессии');c.setAuthor('Ретроспективный анализ • 17.12.2026')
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
 text(L,817,'17 декабря 2026 г.     /     Реверс магнитного поля и фаза прецессии',8.3,'R',mid)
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
 return list(csv.DictReader(open('echo-axis/'+('data' if raw else 'results')+'/'+name+'.csv')))
def ru(v,nd=2):
 return f'{float(v):,.{nd}f}'.replace(',',' ').replace('.',',')
base='https://github.com/Eljah/quantumzirak/tree/main/echo-axis'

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
top(1,'19     /     РУБИДИЙ-87','Можно ли предсказать фазу при реверсе?')
para(106,'В опыте Wang и соавторов магнитное поле вращалось с частотой 480 Гц. За время регистрации оно совершало два оборота. Направление вращения и начальный угол меняли между проходами. Проверяем, сохранится ли связь частоты прецессии с направлением поля.')
sec(179,'Четыре прохода в двух режимах')
trace=csvs('frf_trace',True)
text(L,206,'Фаза, рад',8.7,'B',mid)
for x,t,cl in [(305,'Добавлено −87 нТл',teal),(438,'Компенсация',rust)]:
 ln(x,203,x+14,203,cl,2);text(x+19,206,t,8.7,'B',cl)
x0=L+24;w=(A-24)/4
Y=lambda y:388-24*y
for v in (1,2,3,4,5,6):
 ln(x0,Y(v),B,Y(v));text(x0-7,Y(v)+3,str(v),8.5,'R',mid,'r')
for j in range(4):
 x=x0+j*w
 text(x+w/2,232,['1   •   +x, прямо','2   •   +x, обратно','3   •   −x, прямо','4   •   −x, обратно'][j],8.8,'B',nav,'c')
 if j:ln(x,240,x,367,mid,.5,[2,2])
 X=lambda t:x+6+(w-12)*t*.24
 for a,cl in [(0,teal),(1,rust)]:
  coords=[(X(float(p['local_ms'])),Y(float(p['rad']))) for p in trace if int(p['panel'])==a and int(p['shot'])==j+1]
  for aa,bb in zip(coords,coords[1:]):ln(*aa,*bb,cl,1.3)
 for v in (0,2,4):text(X(v),380,str(v),8.3,'R',mid,'c')
text(W/2,396,'Время от начала каждого прохода, мс',8.9,'R',mid,'c')
legendtext(417,'Кривые восстановлены по цветным штрихам на рис. 3. Первая гармоника даёт ожидаемую смену знаков и модуль добавки около 92 нТл. Одна вертикальная точка растра соответствует 22 мрад.')
sec(475,'Ошибка прогноза формы после удаления фона, мрад')
scores=csvs('frf_scores')
def row(a,h,mode,t):
 r=next(r for r in scores if int(r['panel'])==a and r['mode']==mode and r['holdout']==h)
 return [t]+[ru(r[k+'_mrad']) for k in ('zero','frequency','readout')]
table(491,['Прогноз','Только фон','Частота, 3 и 4','Считывание, 3 и 4'],[row(a,h,'base',s) for a,h,s in [
 (0,'shot','Один проход, −87 нТл'),(1,'shot','Один проход, компенсация'),
 (0,'panel','Весь режим, −87 нТл'),(1,'panel','Весь режим, компенсация')]], [9,267,373,499])
note(628,'Улучшение в первом режиме не повторилось во втором','Чем меньше ошибка, тем лучше прогноз. Модель частоты учитывает фазу, накопленную вдоль пути. Модель считывания учитывает только текущий угол. Обе модели дали большую ошибку при переносе между режимами, чем прогноз без старших гармоник.',101)
src(758,'Источник, оцифровка, формулы и 100 сравнений  /  FRF.md','FRF.md')
src(781,'План, опубликованный до извлечения цветных кривых  /  PLAN.md','PLAN.md')
c.showPage()
top(2,'19     /     КОНТРОЛЬ БИЕНИЯ','Что остаётся без вращения поля')
para(106,'Третья гармоника при вращении 480 Гц приходится на 1 440 Гц. Близкую частоту даёт обычное биение прецессии атомов на двух сверхтонких уровнях. В приложении авторы показали контрольный опыт с отключённым вращением и ослабленной оптической накачкой.')
sec(177,'Контрольная запись из приложения к статье Wang и соавторов')
off=[(max(float(r['local_ms']),0),1000*float(r['delay_us'])-1480) for r in csvs('frf_off',True)]
panel(222,145,(0,2),(-6,14),[0,0.5,1,1.5,2],[-5,0,5,10],['Задержка относительно 1 480 нс, нс','Время, мс'],[('345 вершин линии',teal,off,False)],0)
legendtext(422,'По опубликованной кривой подобрали линейный фон и затухающее колебание. Проверили, как зависит частота минимума ошибки от того, какой участок в начале исключён.')
fit=csvs('frf_off_fit')
table(465,['Пропущено','Частота','Затухание','Ошибка при 1 390 Гц','При 1 440 Гц'],
 [[ru(float(r['cut_ms'])*1000,0)+' мкс',ru(r['frequency_Hz'],0)+' Гц',ru(r['tau_ms'])+' мс',ru(fit[i+1]['rms_ns'],3)+' нс',ru(fit[i+2]['rms_ns'],3)+' нс']
 for i,r in enumerate(fit) if r['mode']=='scan'],[9,156,250,393,499])
sec(598,'Как это меняет результат при вращении')
para(624,'При времени затухания биения 0,5 мс и отдельной амплитуде в каждом проходе ошибка прогноза в первом режиме меняется с 34,34 до 34,83 мрад. Во втором режиме она меняется с 35,00 до 34,95 мрад. При переносе между режимами обе ошибки снова растут.')
note(682,'Что можно заключить','Результат зависит от описания биений. Условия накачки отличаются, поэтому подставлять одну и ту же постоянную затухания как точно известную в обоих опытах нельзя.',78)
src(783,'Контрольные частоты, проверка времени затухания и перенос фазы  /  FRF.md','FRF.md')
c.showPage()
top(3,'19     /     УГЛОВЫЕ СКАНЫ','Как обработка меняет угловой сигнал')
para(106,'В опыте Schultze и соавторов цезиевый магнитометр поворачивали при семи направлениях поля. Чтобы предсказать результат для незнакомого направления, из расчёта каждый раз убирали все измерения при этом угле.')
sec(176,'Цезий. Измеренная частота и прогноз пропущенного угла')
series=[(title,cl,linepoints('cs_predictions','theta_deg',key,figure=8),True) for title,cl,key in [
 ('Опыт',nav,'mean_Hz'),('Фон',teal,'quadratic_loo_Hz'),('Фон и четвёртая',rust,'quadratic_plus4_loo_Hz')]]
panel(222,151,(0,90),(32450,33820),range(0,91,15),[32600,32900,33200,33500,33800],['Частота, Гц','Направление поля, градусы'],series,0)
legendtext(427,'В частотах до выравнивания четвёртая гармоника особенно сильно меняет прогноз на краях диапазона. Среднеквадратичная ошибка возрастает более чем вдвое.')
table(472,['Серия','Направлений','Ошибка фона','С четвёртой'],
 [['Цезий до выравнивания','7','59,97 Гц','134,56 Гц'],['Цезий после выравнивания','7','5,75 Гц','4,61 Гц'],
 ['Рубидий, разность с Рамзеем','14','0,253 нТл','0,281 нТл'],['Рубидий, разность с Раби','14','0,341 нТл','0,395 нТл']],[9,269,382,499])
legendtext(611,'Для цезия фон включает вторую гармонику. В отдельном опыте Kiehl и соавторов на рубидии фон включает косинус угла. Метод Раби усреднён по шести рядам. Ошибки сравниваем внутри строки.')
note(661,'Почему уменьшение ошибки после выравнивания обманчиво','Выравнивание цезиевых серий по общей опорной точке удаляет любой сдвиг, постоянный для данного направления поля. Проверили это внесением сигнала 1 Гц отдельно в синус и косинус четвёртой гармоники.',90)
src(769,'Цезий. Привязка частот и проверка добавками  /  CESIUM.md','CESIUM.md')
src(788,'Рубидий. Смена микроволнового режима  /  HEAD.md','HEAD.md')
c.showPage()
top(4,'19     /     МОДЕЛЬ КСЕНОНА-129','Как реверс создаёт ложный сигнал')
para(106,'В выпуске 18 мы предложили два прохода с одинаковыми конечными углами. В новой модели частота прецессии во вращающейся системе зависит от направления вращения. Для выбранных полей эффективная ось наклонена на 54,736° в одну сторону и на 50,115° в другую.')
sec(179,'Расчёт при нулевой дополнительной анизотропии')
panel(225,145,(0,31),(-410,410),[0,5,10,15,20,25,31],[-400,-200,0,200,400],['Полуразность фазовых ошибок, мкрад','Номер пары'],[('Прежние интервалы',teal,linepoints('spin_trace','j','half_difference_urad'),True)],0)
legendtext(423,'Здесь изображена модель одного свободного спина. В работе Meriles и соавторов парного реверса не было. Расчёт использует частоты того же масштаба, что и в опубликованном опыте.')
table(466,['Обработка','Шаги времени, мкс','Ложная норма','Ошибка при 1 мрад'],
 [['Прежняя','1 046,875 и 953,125','1,091 Гц','8,76 Гц'],['Две помехи','1 046,875 и 953,125','0,000174 Гц','54,26 Гц'],['Две помехи','1 109,375 и 890,625','0,000250 Гц','10,63 Гц']],[9,243,360,499],mark=2)
legendtext(581,'Ложная норма объединяет четыре коэффициента третьей и четвёртой гармоник. Справа приведена наибольшая стандартная ошибка по направлениям в этом пространстве при начальном фазовом шуме 1 мрад. Принята ширина линии 60 Гц.')
note(653,'Частоту надо измерять независимо','При смещении частот двух поправок на 1 Гц ложный остаток для последней строки возрастает до 0,014 Гц. На 201 варианте ведущего поля лучший набор интервалов менялся. Вывод о наличии пространственной сетки из этих данных сделать нельзя.',99)
src(770,'Модель ксенона и проверка интегрированием  /  SPIN.md','SPIN.md')
src(788,'Как наклон поля влияет на чувствительность рубидиевого магнитометра  /  CONE.md','CONE.md')
c.showPage();c.save()
