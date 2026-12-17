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
c=canvas.Canvas('reports/echo-rotor.pdf',pagesize=A4)
c.setTitle('Что видно при вращении в ЯМР');c.setAuthor('Ретроспективный анализ • 17.12.2026')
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
 text(L,817,'17 декабря 2026 г.     /     Вращение образца и магнитного поля в ЯМР',8.3,'R',mid)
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
 return list(csv.DictReader(open('echo-rotor/'+('data' if raw else 'results')+'/'+name+'.csv')))
def ru(v,nd=2):
 return f'{float(v):,.{nd}f}'.replace(',',' ').replace('.',',')
base='https://github.com/Eljah/quantumzirak/tree/main/echo-rotor'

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
top(1,'18     /     СПЕКТР ГЛИЦИНА','Откуда в ЯМР четвёртая боковая полоса')
para(106,'При вращении порошка под магическим углом меняется ориентация кристаллитов относительно поля. Направление самого поля за оборот остаётся прежним. Для проверки посмотрим, насколько хорошо обычная анизотропия химического сдвига описывает высокие порядки спектра.')
sec(180,'Углерод-13 в карбоксильной группе глицина')
g=[r for r in csvs('fid_bands') if r['tensor']=='static_refit' and r['halfwidth_Hz']=='300']
total=sum(float(r['integral']) for r in g)
text(L,207,'Доля измеренной площади 13 линий, %',8.5,'B',mid)
for x,cl,lab in [(L+295,teal,'Спектр MAS'),(L+405,rust,'По статике')]:
 rect(x,199,8,8,cl)
 text(x+13,207,lab,8.6,'B',cl)
x0=L+29;dw=(A-34)/13
for r in g:
 k=int(r['k']);x=x0+(k+6)*dw
 if abs(k) in (3,4):rect(x,222,dw,153,pale)
for v in [0,4,8,12,16]:
 y=375-v*8.5
 ln(x0,y,B-6,y);text(x0-6,y+3,str(v),8.5,'R',mid,'r')
for r in g:
 k=int(r['k']);x=x0+(k+6.5)*dw
 text(x,390,str(k).replace('-','−'),8.7,'B' if abs(k) in (3,4) else 'R',nav,'c')
 for d,colr,tag in [(-10,teal,'integral'),(1,rust,'predicted')]:
  v=float(r[tag])*850/total
  rect(x+d,375-v,9,v,colr)
text((x0+B)/2,406,'Номер боковой полосы относительно центральной линии',8.5,'R',mid,'c')
legendtext(431,'Заливкой выделены четыре проверяемые полосы. Шаг 1 058,68 Гц и масштаб площадей определены по пяти другим линиям. Обе серии делятся на одну и ту же сумму измеренных площадей.')
sec(488,'Как получен прогноз')
para(511,'По отдельному статическому спектру восстановили три главных значения тензора химического сдвига. Рассчитали накопленную фазу при вращении, преобразовали сигнал в спектр и усреднили по ориентациям кристаллитов. В модели только анизотропия второго ранга.')
table(565,['Сумма по полосам −4, −3, +3 и +4','Доля площади','Расхождение'],
 [['Измерение при вращении','31,62%','—'],['Прогноз по статическому спектру','32,91%','+1,29 п. п.']],
 [9,370,498],23,0)
note(664,'Номер полосы и порядок взаимодействия различаются','Фаза входит в комплексную экспоненту. Даже простая периодическая модуляция частоты создаёт много боковых полос. Для четырёх выбранных линий средняя абсолютная относительная ошибка прогноза площадей составляет 4,01%.',91)
src(782,'Два спектра ssNake, тензор и независимый расчёт  /  FID.md','FID.md')
c.showPage()

top(2,'18     /     УГОЛ ВРАЩЕНИЯ','Как возникает ложный сигнал в ЯМР')
para(106,'В опыте Zandomeneghi и соавторов изменяли угол между осью ротора и полем. На графике показан модуль расщепления линии дейтерия. При переходе через магический угол знак меняется. Липидные диски могут при этом ориентироваться двумя способами.')
sec(177,'Один набор данных с двумя ветвями выше 54,74°')
def P2(t):return (3*math.cos(math.radians(t))**2-1)/2
r2=csvs('vas_models')[1]
def calc(t,m):return (float(r2['intercept2'])+float(r2['b2'])*P2(t))*m
p=csvs('vas_points')
def branch(tag):
 return [(float(v['angle_deg']),float(v['ratio'])) for v in p if v['branch']==tag]
curves=[('B',teal,1,0,53),('D',rust,-1,60,85),('C',nav,-2,67,85)]
panel(223,156,[0,90],[0,1.08],[0,15,30,45,60,75,90],[0,.25,.5,.75,1],
      ['Модуль расщепления / статическое значение','Угол оси ротора с полем, градусы'],
      [(tag,cl,[(t,calc(t,m)) for t in range(aa,bb+1)],False) for tag,cl,m,aa,bb in curves],2)
for tag,cl,m,aa,bb in curves:
 for t,v in branch(tag):
  dot(L+36+(A-46)*t/90,379-v*156/1.08,2.45,cl)
x=L+36+(A-46)*54.73561/90
ln(x,223,x,379,mid,.65,[2,2])
text(x-5,238,'54,74°',8.5,'B',mid,'r')
legendtext(435,'Точки восстановлены с рисунка. Линии получены без члена четвёртого ранга. B и D соответствуют поперечной ориентации директора жидкого кристалла, C — продольной.')
sec(489,'Добавляет ли что-то член четвёртого ранга?')
table(510,['Модель','Ошибка прогноза без P4','С добавкой P4','p'],
 [['Без учёта знака и ориентации','0,3272','0,1984','0,0000077'],
  ['С учётом знака и ориентации','0,0302','0,0299','0,208']],[9,320,420,498],24,1,9.0)
legendtext(608,'24 группы измерений при 19 углах. При проверке прогноза исключали все точки одного угла сразу. Значения p условны, поскольку исходные ошибки точек на рисунке не даны.')
note(662,'Что осталось после проверки устойчивости','У ветви B отдельно получилось p = 0,023. При исключении одного угла значение доходит до 0,055, при смещениях ординат на три пикселя — до 0,267. Для общего набора сильная зависимость объясняется знаком расщепления и ориентацией образца.',93)
src(782,'Оцифровка, модели углов и контроль на натрии-23  /  VAS.md','VAS.md')
c.showPage()
top(3,'18     /     СИНХРОНИЗАЦИЯ','Что меняет метка положения ротора')
para(108,'В опыте Hempel и соавторов на вытянутом поликарбонате запускали измерение с разной задержкой после метки ротора. Для пяти спектральных линий удалось восстановить 16 фаз и повтор начального положения. Известны относительные фазы запуска.')
sec(180,'Прогноз по другой половине оборота')
traces=[r for r in csvs('phase_traces') if r['ssb']=='-2' and int(r['index'])<16]
series=[(name,cl,[(float(r['deg']),1000*float(r[key])) for r in traces],True) for name,cl,key in
 [('Опыт',teal,'intensity'),('По второй гармонике',rust,'opposite_h2')]]
panel(227,132,[0,360],[28,48],range(0,361,60),[28,32,36,40,44,48],
      ['Интенсивность × 1 000, линия −2','Относительная фаза старта, градусы'],series,0)
legendtext(414,'Для каждой половины оборота прогноз построен по восьми положениям из другой половины. На графике показана одна полоса. Ошибки ниже объединяют 80 прогнозов по пяти полосам в исходных единицах рисунка.')
a=csvs('phase_summary')
table(469,['Начальная точка','Среднее','Вторая гармоника','Вторая и четвёртая'],
 [[label,ru(r['rms_mean'],6),ru(r['rms_h2'],6),ru(r['rms_h24'],6)] for r,label in zip(a,['Отметка 0°','Повтор при 360°'])],[9,188,338,496],23)
para(566,'Вторая гармоника уменьшает общую ошибку примерно вдвое. Для четвёртой нет устойчивого дополнительного улучшения. Сдвиг центров маркеров в пределах половины пикселя может изменить знак небольшого различия между последними двумя столбцами.')
src(623,'Оцифровка 85 маркеров, контроль фазы и разрешения  /  PHASE.md','PHASE.md')
note(648,'Контроль на других архивах','В семи протонных спектрах воды есть узкие спутники на двойной частоте вращения. На тройной и четверной такой устойчивости нет. В пяти эхо-сигналах хлора-35 четвёртый порядок приходится близко к краю полосы регистрации. Это ограничивает чувствительность.',91)
src(761,'Вода в порах диоксида кремния  /  MAS.md','MAS.md')
src(781,'Комплексные файлы Bruker, метаданные скорости и края спектра  /  WAR.md','WAR.md')
c.showPage()

top(4,'18     /     КСЕНОН-129','Когда вращается само поле')
para(106,'В опыте Meriles и соавторов образец ксенона был неподвижен, а поле вращалось с частотой 2 кГц. Шаг косвенного времени 1 мс охватывал два оборота. За целое число оборотов вклад синуса или косинуса в накопленную фазу равен нулю.')
sec(178,'Как шаг по времени меняет чувствительность')
a=[r for r in csvs('xe_steps') if r['width_Hz']=='60']
text(L,205,'Минимальный отклик фазы, мкрад/Гц',8.6,'B',mid)
text(B,205,'32 точки  /  ширина 60 Гц',8.6,'B',teal,'r')
x0=L+30;dw=(A-35)/17
for v in [0,25,50,75,100]:
 y=350-1.23*v
 ln(x0,y,B-5,y)
 text(x0-6,y+3,str(v),8.5,'R',mid,'r')
for r in a:
 k=int(r['k']);x=x0+(k+8.5)*dw
 z=1e6*float(r['smin_rad_Hz'])
 if z>0:rect(x-7,350-z*1.23,14,z*1.23,teal if k==-7 else mid)
 else:dot(x,350,2.9,rust)
 if k%2==0:text(x,365,ru(r['step_us'],2).rstrip('0').rstrip(','),8,'R',nav,'c')
 if k==-7:text(x,350-z*1.23-6,'890,625',8.4,'B',teal,'c')
text((x0+B)/2,384,'Шаг косвенного времени, мкс',8.6,'R',mid,'c')
legendtext(412,'Расчёт для заданных в статье 32 приращений и 17 возможных шагов. Точки внизу означают потерю хотя бы одной из четырёх квадратур. У исходного шага 1 000 мкс теряются все четыре. График показывает чувствительность модели, без подгонки экспериментальной частоты.')
sec(483,'Как отделить ошибку завершения оборота')
para(506,'При изменении шага меняется и конечный угол поля. Если считывание зависит от этого угла, его ошибка может полностью имитировать сигнал. Поэтому дополнительно рассмотрели пару проходов с противоположным вращением и согласованными конечными углами.')
table(559,['Вариант измерения','Шаг, мкс','Доступные квадратуры'],
 [['Опубликованная сетка','1 000','0 из 4'],['Парное вращение, прогноз','1 046,875 и 953,125','4 из 4']],[9,334,498],23,1)
note(652,'Что даёт пара проходов','В разности исчезает общая ошибка конечного угла, а фазы гармоник удваиваются. На искусственных сигналах восстановлены все четыре коэффициента. Эффекты, меняющие знак при реверсе, требуют отдельного контроля. Архивный опыт не даёт предела для кубической анизотропии.',98)
src(768,'Интеграл частоты, 85 сеток и 45 парных вариантов  /  XE.md','XE.md')
link(786,'Исходные таблицы, публикации, код и отчёт  /  QuantumZirak',base)
c.showPage()
c.save()
