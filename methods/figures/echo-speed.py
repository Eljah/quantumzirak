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
c=canvas.Canvas('reports/echo-speed.pdf',pagesize=A4)
c.setTitle('Как фаза зависит от скорости вращения');c.setAuthor('Ретроспективный анализ • 17.12.2026')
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
 text(L,817,'17 декабря 2026 г.     /     Как фаза зависит от скорости вращения',8.3,'R',mid)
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
 return list(csv.DictReader(open('echo-speed/'+('data' if raw else 'results')+'/'+name+'.csv')))
def ru(v,nd=2):
 return f'{float(v):,.{nd}f}'.replace(',',' ').replace('.',',')
base='https://github.com/Eljah/quantumzirak/tree/main/echo-speed'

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
top(1,'20     /     РУБИДИЙ-87','Что меняется со скоростью вращения')
para(106,'Если частота прецессии зависит от направления поля, за тот же угол при вдвое более медленном вращении набегает вдвое большая фаза от такого сдвига. Проверили, какие данные сохранились при разных скоростях и какие обычные явления могут дать ту же зависимость.')
sec(180,'Рубидий. В какую сторону указывает измеренное поле')
r=[v for v in csvs('rates_vector') if v['fig']=='14' and v['method']=='centroid']
xx=[480,720,960,1200,1440]
panel(223,142,(475,1445),(73,77.5),xx,[73,74,75,76,77],['Азимут, градусы','Частота вращения поля, Гц'],[('Поперечная составляющая',teal,[(float(z['setting']),float(z['angle_deg'])) for z in r],True)],0)
legendtext(418,'Серия найдена в патентной публикации группы Wang. Две измеренные компоненты восстановлены по рис. 14. Угол на графике вычислен из них. Это направление оценки остаточного поля в плоскости вращения, а не сам угол поворота катушек.')
table(478,['Частота, Гц','По x, нТл','По y, нТл','Модуль, нТл','Азимут, °'],
 [[str(x)]+[ru(z[t]) for t in ['Bx_nT','By_nT','norm_nT','angle_deg']] for x,z in zip(xx,r)],[9,170,280,395,499],step=22)
note(632,'Один общий коэффициент усиления не объясняет поворот','На краях диапазона модуль различается на 6,81%, азимут на 3,29°. Неизвестно, как менялись условия измерения. Сохранены оценки по первой гармонике. Фазы третьей и четвёртой гармоник для пяти скоростей по рисунку восстановить нельзя.',101)
src(761,'Данные патента, калибровка и точность оцифровки  /  RATES.md','RATES.md')
src(783,'Все данные и ограничения выпуска  /  README.md','README.md')
c.showPage()
top(2,'20     /     НЕЙТРОНЫ','Что меняет фиксированное время пролёта')
para(106,'В опыте Danner и соавторов поле вращалось в одном плече нейтронного интерферометра. При каждой скорости амплитуду подбирали для замыкания цикла спина. За время пролёта поле успевало пройти разные углы. Ожидаемый сдвиг фазы растёт с частотой.')
sec(180,'Сдвиг фазы относительно невращающегося поля')
d=csvs('neutron_summary',True)
series=[(s,cl,[(float(z['f_kHz']),float(z['phase_rad'])) for z in d if z['mirror']==str(i)],True)
        for i,(s,cl) in enumerate([('Без зеркала',teal),('С зеркалом',rust)])]
panel(226,137,(0,20),(-.01,1.4),[0,5,10,15,20],[0,.4,.8,1.2],['Фаза, рад','Частота вращения, кГц'],series,1)
legendtext(418,'Зеркало служило анализатором поляризации нейтронов. По 264 точкам восьми интерферограмм отдельно восстановили разности фаз. Расхождения со сводкой не превышают 7 мрад при равных весах.')
sec(482,'Ошибка прогноза пропущенной частоты, мрад')
v=csvs('neutron_models')
table(499,['Условия','Линейная','Обратная','Обе зависимости'],
 [[s]+[ru(next(z['loo_mrad'] for z in v if z['mirror']==str(i) and z['min_kHz']=='2.5' and z['max_kHz']=='20.0' and z['model']==k)) for k in ['linear','inverse','both']] for i,s in enumerate(['Без зеркала','С зеркалом'])],[9,230,345,499])
legendtext(591,'В каждой модели есть свободная константа. Прогнозы получены поочерёдным исключением одной из восьми частот от 2,5 до 20 кГц. При удалении нижнего края вывод для первой серии меняется.')
note(654,'Почему в этом опыте важен момент входа нейтрона','В расчёте с равномерно распределённым азимутом входа линейный отклик на четвёртую гармонику исчезает при усреднении. В графиках нет разделения по начальному углу. Метки времени в архиве ILL не удалось проверить без авторизации.',101)
src(782,'Интерферограммы, сравнение моделей и интегрирование спина  /  NEUTRON.md','NEUTRON.md')
c.showPage()
top(3,'20     /     КОНТРОЛИ','Когда обратная частота работает')
para(106,'В алмазе оптическими импульсами меняли состояние одиночного спина. Путь задавали в пространстве квантовых состояний. Во время обхода обычный сдвиг частоты даёт динамическую фазу, пропорциональную длительности цикла.')
sec(179,'NV-центр в алмазе. Три из семи отстроек')
nv=csvs('geo_nv',True)
series=[(lab,cl,[(float(z['t_ns']),float(z['dynamic_deg'])) for z in nv if float(z['detuning_MHz'])==val],True) for val,lab,cl in [(1.637,'+1,637 МГц',teal),(.537,'+0,537 МГц',rust),(-.003,'−0,003 МГц',mid)]]
panel(220,133,(195,1005),(-5,320),[200,400,600,800,1000],[0,100,200,300],['Фаза, градусы','Длительность цикла, нс'],series,0)
legendtext(406,'Для шести отстроек из семи линейная зависимость от времени цикла улучшила прогноз пропущенной длительности по сравнению с константой. Около нулевой отстройки выигрыш исчез.')
sec(466,'ЯМР. Когда нужно учесть скорость движения поля')
para(490,'В опыте Suter и соавторов наклон задан в системе отсчёта детектора. Для каждой из двух серий поочерёдно исключали пары противоположных скоростей. В таблице дана ошибка прогноза фазы за период, пересчитанная из частоты спектральной линии.')
v=csvs('mag_scores')
table(550,['Наклон','Медленное вращение, циклы','С учётом скорости, циклы'],
 [[lab]+[ru(z['cv_turn_cycles'],4) for z in v if z['panel']==i and z['variant']=='base'] for i,lab in [('a','62,1°'),('b','116,1°')]],[9,275,499])
note(644,'Контроль после эха на сверхпроводящем кубите','При исключении отдельных времён модель с обратной частотой снижает ошибку с 68 до 55 мрад. Когда по одной половине диапазона предсказываем вторую, ошибка растёт с 90 до 108 мрад. Результат зависит от способа проверки.',98)
src(766,'Два опыта с управлением состоянием  /  GEO.md','GEO.md')
src(788,'Протонный ЯМР и прецессия во вращающейся системе  /  MAG.md','MAG.md')
c.showPage()
top(4,'20     /     ПРОЕКТ ПРОВЕРКИ','Зачем поворачивать весь прибор')
para(106,'В модели с коэффициентами катушек 1,01 и 0,99 обычный зеемановский сдвиг создаёт четвёртую гармонику. Её фазовая амплитуда падает с 0,0766 до 0,0255 мрад при увеличении частоты от 480 до 1 440 Гц. Это пример с заданной погрешностью, без оценки реальных катушек.')
sec(179,'Как меняется внешний сигнал при повороте вокруг оси конуса')
ang=[v for v in csvs('angle') if v['background']=='constant' and float(v['deg'])*2==int(float(v['deg'])*2)]
panel(223,143,(0,180),(0,2.04),[0,30,45,60,90,120,150,180],[0,.5,1,1.5,2],['Модуль разности при амплитуде 1','Угол поворота установки, градусы'],[(lab,cl,[(float(v['deg']),float(v[k])) for v in ang],False) for k,lab,cl in [('chord3','Третья',teal),('chord4','Четвёртая',rust)]],1)
legendtext(420,'Измерения сравниваются при одинаковой фазе относительно катушек. Неизменная помеха прибора сокращается. Внешняя четвёртая гармоника меняет знак при 45° и повторяется при 90°.')
sec(483,'Пять положений для независимой проверки прогноза')
para(509,'Берём пять азимутов установки через 72° и пять скоростей для каждого. В расчёте добавляем помеху 5 Гц, связанную с прибором, и внешнюю гармонику 1 Гц. По четырём положениям предсказываем пятое. Повторяем для обеих гармоник и всех углов.')
para(577,'Без случайного шума модель только с помехой ошибается на 1,25 Гц. Модель с внешним членом восстанавливает сигнал с вычислительной точностью. Если при 144° помеха прибора выросла на 0,05 Гц, исключение этого угла выявляет ошибку 0,05 Гц.')
note(650,'Что ещё остаётся неразличимым','Возмущение, неподвижное в лаборатории, может пройти эту проверку. Для поиска направления относительно звёзд нужны точные времена, контроль поля и повторение при другой ориентации лаборатории. Свидетельств пространственной сетки эти данные не дают.',105)
src(781,'Расчёт катушек, весов и синтетический контроль по углам  /  SEPARATION.md','SEPARATION.md')
c.showPage();c.save()
