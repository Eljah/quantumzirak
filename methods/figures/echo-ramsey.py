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
c=canvas.Canvas('reports/echo-ramsey.pdf',pagesize=A4)
c.setTitle('Импульсы Рамзея и четвёртая гармоника');c.setAuthor('Ретроспективный анализ • 17.12.2026')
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
 text(L,817,'17 декабря 2026 г.     /     Импульсы Рамзея и четвёртая гармоника',8.3,'R',mid)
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
 return list(csv.DictReader(open('echo-ramsey/'+('data' if raw else 'results')+'/'+name+'.csv')))
def ru(v,nd=2):
 return f'{float(v):,.{nd}f}'.replace(',',' ').replace('.',',')
base='https://github.com/Eljah/quantumzirak/tree/main/echo-ramsey'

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
def signed(a,nd=3):return ('+' if float(a)>0 else '−' if float(a)<0 else '')+ru(abs(float(a)),nd)
def xy(x,y,xm,ym,y0,h):
 return L+36+x/xm*(A-46),y0+h-y/ym*h
nav2='#485B9C'
top(1,'22     /     ИТТЕРБИЙ-172','Как различить причины одного сигнала')
para(106,'При повороте лаборатории вместе с Землёй в показаниях иона искали четыре волны за звёздные сутки. Оценка амплитуды составила 0,657 процентного пункта. Совместная проверка третьей и четвёртой гармоник дала p = 0,0821 при пороге 0,05.',10.6,15)
sec(177,'Как меняется прогноз с углом крайних импульсов')
a=[v for v in csvs('pulse_response') if v['width_us']=='14.95' and v['kappa']=='0.13000']
assert len(a)==19
leg=[('Квадратичный',teal,'rank2_pp'),('Ранг 4',rust,'rank4_pp'),('Считывание',nav2,'efficiency_pp')]
panel(223,160,(0,90),(-1.5,1.5),[0,15,35,45,60,75,90],[-1.5,-1,-.5,0,.5,1,1.5],['Сигнал со знаком, п. п.','Угол первого и последнего поворотов, градусы'],[(s,cl,[(int(v['angle_deg']),float(v[key])) for v in a],False) for s,cl,key in leg])
x=L+36+(A-46)*35/90
ln(x,223,x,383,mid,.6,[2,3])
for s,cl,key in leg:dot(x,303-float(a[7][key])*160/3,3.3,cl)
legendtext(440,'Линии дают линейное приближение, таблица учитывает нелинейность. Каждый механизм отдельно настроен на один и тот же сигнал при 90°. Минус означает сдвиг фазы на половину периода. Данных о таком измерении при 35° в архиве нет.')
harm4={r['channel']:100*float(r['angle35']) for r in csvs('signals') if r['order']=='4'}
at35={'rank2_pp':harm4['kappa'],'rank4_pp':harm4['lambda'],'efficiency_pp':a[7]['efficiency_pp']}
rows=[[name,signed(a[-1][key]),signed(at35[key])] for name,key in [('Квадратичный сдвиг уровней','rank2_pp'),('Возмущение четвёртого ранга','rank4_pp'),('Эффективность считывания','efficiency_pp')]]
table(497,['Гипотеза','При 90°, п. п.','При 35°, п. п.'],rows,[9,383,496],25,1)
note(628,'При 35° в одной модели сигнал меняет знак','В расчёте меняются только первый и последний повороты спина. Все 5 750 внутренних импульсов сохранены. Угол 35° выбрали по идеальной модели. Затем проверили конечную длительность импульсов и нелинейный отклик.',94)
src(753,'Как устроена модель восьми подуровней  /  PULSES.md','PULSES.md')
src(774,'Нелинейный расчёт и контроль угла  /  ANGLES.md','ANGLES.md')
c.showPage()

top(2,'22     /     КАЛИБРОВКА','Как проверить масштаб сдвига')
para(106,'Для перехода от доли светлых исходов к сдвигу уровней нужна калибровка. В статье Dreissen и соавторов указано 0,13 рад/с. Буквальная подстановка в формулу приложения с указанными параметрами ловушки даёт по модулю 0,03289 рад/с.',10.6,15)
sec(176,'Пять точек из доклада Dreissen, MITP 2022')
v=csvs('slide_fit');p=[r for r in csvs('slide_points') if r['k_model']=='free']
def theory(t,k,C):
 z=sum(w/64*complex(math.cos(t*k*i*i/4),-math.sin(t*k*i*i/4)) for w,i in zip([9,15,5,35],[1,3,5,7]))
 return C*abs(z)**2
series=[]
for key,lab,cl in [('article','0,13 рад/с',teal),('formula','0,03289 рад/с',rust)]:
 r=next(u for u in v if u['part']=='marker' and u['threshold']=='150' and u['omit']=='0' and u['scale_model']=='free' and u['k_model']==key)
 series.append((lab,cl,[(i/50,theory(i/50,float(r['abs_k_rad_s']),float(r['scale']))) for i in range(161)],False))
panel(222,154,(0,3.2),(0,.8),[0,.5,1,1.5,2,2.5,3],[0,.2,.4,.6,.8],['Вероятность возврата','Время свободной эволюции, с'],series)
for r in p:
 x,y=xy(float(r['time_s']),float(r['retrieval']),3.2,.8,222,154)
 dot(x,y,4.1,'#FFFFFF');dot(x,y,2.9,nav)
legendtext(430,'Точки восстановлены со слайда 34. Для двух расчётных кривых независимо подобран множитель считывания. При свободных множителе и сдвиге оценка модуля равна 0,122 рад/с. Условия съёмки и принадлежность пяти точек к основной серии неизвестны.')
sec(500,'Чувствительность при рабочем значении 0,13 рад/с')
table(520,['Вариант расчёта','Доля возврата','Производная по κ, с'],[['Мгновенные импульсы','0,40466','−4,411'],['Длительность 14,95 мкс','0,39394','−4,492']],[9,338,497],24)
note(622,'Почему оставлены обе шкалы','Сканирование по времени лучше согласуется с 0,13 рад/с. Источник расхождения с формулой остаётся открытым. На обеих шкалах при переходе от 90° к 35° меняется относительный знак отклика четвёртого ранга.',93)
src(738,'Точки доклада и допущения  /  SLIDE.md','SLIDE.md')
src(757,'Чувствительность на рисунке S1  /  CURVE.md','CURVE.md')
src(776,'Параметры ловушки, поля и управления  /  TRAP.md','TRAP.md')
c.showPage()

top(3,'22     /     ДАННЫЕ И КОНТРОЛИ','Что меняет отбор измерений')
para(106,'В архиве 77 файлов со счётчиками и временем UTC. В 11 840 непустых строках зарегистрировано 143 013 светлых исходов из 341 141 годного цикла. Строки содержат группы измерений. Время каждого отдельного цикла неизвестно.',10.6,15)
sec(178,'У всех ли файлов согласуются длительности')
a=csvs('header_fit')
labels=['Все файлы','Согласованные заголовки','Без нулевой длительности','Без двух сокращённых значений']
table(198,['Выборка','Файлов','Циклов','Волна 4, п. п.','p для 3 и 4'],[[lab,v['files'],ru(v['cycles'],0),ru(100*float(v['amp4']),3),ru(v['p'],4)] for lab,v in zip(labels,a)],[9,247,333,423,498],24,1)
legendtext(342,'У 11 файлов полная длительность программы расходится с числом блоков и длительностью импульса. Интервалы между записями не подтверждают такого сокращения. Эти файлы оставлены в основной выборке.')
sec(417,'Если бы удалось восстановить пропущенные исходы')
para(444,'Во время радиочастотной программы отмечен 1 061 случай гашения. Подставляли в пропуски все возможные сочетания светлых и тёмных исходов через точные границы линейной оценки. Для синусной части четвёртой волны получили следующий диапазон.',10.2,15)
a=csvs('selection_bounds')[0]
x0=L+13; x1=B-13
for x,lab,v in [(x0,'Минимум','s_min'),((x0+x1)/2,'Исходная оценка','s4'),(x1,'Максимум','s_max')]:
 anchor='l' if x==x0 else 'r' if x==x1 else 'c'
 text(x,520,lab,9,'B',mid,anchor)
 text(x,545,signed(float(a[v])*100)+' п. п.',14,'B',teal,anchor)
legendtext(582,'Это пределы влияния только указанных потерь на конкретную оценку. В них не включены случайный разброс измерений и другие механизмы отбора.')
note(633,'Что остаётся неразличимым','В искусственном примере достаточно изменения отношения вероятностей допуска светлого и тёмного исходов примерно на ±2,7%. Общая доля годных циклов при этом не меняется. Наличие такого отбора в эксперименте не показано.',93)
src(752,'Условия включения записей и контроль времени  /  HEADERS.md','HEADERS.md')
src(773,'Отбор циклов и границы для пропусков  /  SELECTION.md','SELECTION.md')
c.showPage()

top(4,'22     /     ПРОВЕРКА ПРОГНОЗА','Сохраняется ли сигнал со временем')
para(106,'Один набор неподвижных осей связывает фазы и амплитуды всех четырёх звёздных гармоник. Подобрали ориентацию на одной части архива, затем рассчитали спиновый отклик для другой. Граница проходит 15 февраля 2022 года в 00:00 UTC.',10.6,15)
sec(178,'Ошибка прогноза в процентных пунктах')
v=csvs('replay')
rows=[]
for label,r in zip(['Из начала в конец серии','Из конца в начало серии'],v[1:]):
 rows.append([label]+[ru(100*float(r[k]),5) for k in ['rmse_bg','rmse_linear','rmse_spin']])
weights=[int(r['test_cycles']) for r in csvs('sky_fit')[1:]]
rows.append(['Вместе']+[ru(100*math.sqrt(sum(w*float(r[k])**2 for w,r in zip(weights,v[1:]))/sum(weights)),5) for k in ['rmse_bg','rmse_linear','rmse_spin']])
table(199,['Направление переноса','Фон','Линейная модель','Все импульсы'],rows,[9,245,378,498],24,2)
legendtext(319,'Меньшая ошибка лучше. Фон включает смещения по датам и четыре солнечные волны. Разница между моделями мала и меняет знак при обратном переносе. Число знаков в таблице позволяет сравнить расчёты на одной выборке.')
sec(399,'Как проверить механизм в следующей серии')
para(424,'Чередовать пары крайних поворотов на 0°, 35° и 90°. Сохранять время каждого цикла и обе компоненты фазы. Отдельно измерять эффективность возбуждения и форму короткого импульса. Для каждой компоненты взять одну и ту же разность.',10.3,15)
rect(L,488,A,51,pale)
text(W/2,520,'Z = Y(35°) − 0,7125 Y(0°) − 0,3089 Y(90°)',15,'B',nav,'c')
legendtext(563,'При принятой калибровке такая комбинация в первом порядке убирает общий множитель считывания и квадратичный сдвиг. Если эффективность независимо меняется для разных углов, компенсация теряется. В архиве измерен только вариант 90°.')
note(638,'Пространственную сетку эти данные не подтверждают','Совпадение периода само по себе не определяет механизм сдвига. Предложенный тест различает конкретные члены гамильтониана. Даже положительный результат потребует установить, откуда возникло взаимодействие.',90)
src(749,'Проверка общей ориентации  /  SKY.md','SKY.md')
src(766,'Нелинейный перенос  /  REPLAY.md','REPLAY.md')
src(783,'Три угла и ограничения по шуму  /  ANGLES.md','ANGLES.md')
c.save()
