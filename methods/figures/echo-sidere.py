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
c=canvas.Canvas('reports/echo-sidere.pdf',pagesize=A4)
c.setTitle('Звёздные сутки и квантовое измерение');c.setAuthor('Ретроспективный анализ • 17.12.2026')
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
 text(L,817,'17 декабря 2026 г.     /     Звёздные сутки и квантовое измерение',8.3,'R',mid)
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
 return list(csv.DictReader(open('echo-sidere/'+('data' if raw else 'results')+'/'+name+'.csv')))
def ru(v,nd=2):
 return f'{float(v):,.{nd}f}'.replace(',',' ').replace('.',',')
base='https://github.com/Eljah/quantumzirak/tree/main/echo-sidere'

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
from datetime import date
top(1,'21     /     ОДИНОЧНЫЙ ИОН','Есть ли сигнал на звёздных сутках')
para(106,'На одном ионе иттербия-172 проверили, меняется ли доля светлых исходов при повороте лаборатории вместе с Землёй. Ищем колебания с периодами около 7 ч 59 мин и 5 ч 59 мин. Такие периоды могут возникнуть у отклика с симметрией куба.',10.6,15)
sec(176,'Доля светлых исходов за каждую дату UTC')
days=csvs('ion_days')
xs=[((date.fromisoformat(a['utc_date'])-date(2022,1,27)).days,100*float(a['fraction'])) for a in days]
panel(222,133,(0,38),(30,55),[0,5,10,15,20,25,30,35,38],[30,35,40,45,50,55],['Доля, %','Дни от 27 января 2022 года'],[('Архив Dreissen и соавторов',teal,[],False)],0)
for j,v in xs:
 x=L+36+(A-46)*j/38
 dot(x,355-(v-30)*133/25,2.65,teal)
legendtext(412,'В 77 файлах осталось 11 840 непустых записей с метками времени. В них 143 013 светлых исходов из 341 141 годного цикла. Пропущенный день не заполняли. В расчёте использованы записи внутри каждого дня. Для каждого дня разрешён свой средний уровень.')
sec(488,'Как меняется результат при разных допущениях')
tests=csvs('ion_test')
rows=[]
for name,tag in [('Основная модель','main'),('Линейный тренд внутри дня','day_slope'),('Свободный дрейф суточных волн','drift'),('Без серий 3 и 4 февраля','omit_runs_feb3_4')]:
 v=next(x for x in tests if x['case']==tag)
 rows.append([name,ru(v['delta'],3),ru(v['p'],4)])
table(507,['Условия','Снижение суммы квадратов','p'],rows,[9,398,498],22,0)
note(646,'Заранее выбранный порог 0,05 не пройден','Одновременно добавили две звёздные гармоники к солнечным порядков 1–4 и звёздным порядков 1–2. В 820 из 9 999 контрольных расчётов выигрыш оказался не меньше наблюдаемого. С поправкой на конечное число расчётов p = 0,0821.',91)
src(763,'Источник данных, процедура отбора и амплитуды  /  ION.md','ION.md')
src(781,'План основной проверки  /  PLAN.md','PLAN.md')
c.showPage()

top(2,'21     /     КОНТРОЛЬ ПЕРИОДА','Чем отличаются соседние периоды')
para(106,'Поменяли базовый период и при каждом значении снова проверили третью и четвёртую гармоники вместе. Чем больше снижение суммы квадратов, тем сильнее улучшилась подгонка к тем же показаниям иона.',10.6,15)
sec(176,'Где находится максимум на сетке из 96 периодов')
scan=csvs('bands_scan')
pts=[(float(v['offset']),float(v['delta_rss'])) for v in scan]
def px(v):return L+36+(v+12)*(A-46)/24
def py(v):return 368-v*146/5
panel(222,146,(-12,12),(0,5),[-12,-9,-6,-3,0,3,6,9,12],[0,1,2,3,4,5],['Снижение взвешенной суммы квадратов','Сдвиг частоты от солнечной, в единицах годового биения'],[],0)
for seq in (pts[:48],pts[48:]):
 for (x,v),(x2,v2) in zip(seq,seq[1:]):ln(px(x),py(v),px(x2),py(v2),teal,1.5)
 for x,v in seq:dot(px(x),py(v),1.4,teal)
for x,shift,dy,lab,tone in [(1,-29,-19,'Звёздная',rust),(1.75,28,-9,'Максимум',nav)]:
 y=py(dict(pts)[x]);xx=px(x);dot(xx,y,3.5,tone)
 ln(xx,y,xx+shift,y+dy,tone,.7)
 text(xx+shift+(4 if shift>0 else -4),y+dy+3,lab,8.7,'B',tone,'l' if shift>0 else 'r')
legendtext(426,'Ноль совпадает с уже учтённым солнечным фоном. Значение +1 соответствует звёздным суткам. Максимум при +1,75 даёт базовый период 85 988 с. Разница со звёздным периодом составляет около трёх минут.')
sec(498,'Какую часть звёздной волны сохраняет расписание')
window=csvs('bands_window')
rows=[[lab,ru(float(v['min_norm'])*100,1)+'%',ru(float(v['max_norm'])*100,1)+'%'] for lab,v in zip(['Основной фон','Также зеркальные частоты','Вместо зеркальных частот — дрейф фона'],window)]
table(518,['Что вычитаем','Минимум нормы','Максимум нормы'],rows,[9,370,498],23)
note(641,'Максимум не выделяется среди контрольных расчётов','На каждом повторе заново перебирали все 96 периодов. В 6 168 из 9 999 случаев максимум был не меньше наблюдаемого. Для поиска по сетке p = 0,6169. Эта дополнительная проверка отвечает на другой вопрос, чем исходный тест.',94)
src(767,'Коэффициенты, проекторы и перестановки знаков  /  BANDS.md','BANDS.md')
c.showPage()

top(3,'21     /     ПЕРЕНОС ФАЗЫ','Сохраняется ли фаза при повторе')
para(106,'Если волна связана с неподвижным направлением в пространстве, её фаза должна пригодиться для прогноза на другом отрезке. Проверили это на трёх установках. Единицы и источники погрешностей у них разные.',10.6,15)
sec(176,'Один ион иттербия-172. Ошибка в процентных пунктах')
a=csvs('servo_fit')
rows=[]
for k,lab in [('none','Без служебных каналов'),('loss','С учётом доли отбора'),('joint','Также с полем и стабилизацией')]:
 v=next(r for r in a if r['min_n']=='0' and r['model']==k)
 rows.append([lab,ru(100*float(v['cv_rmse_without']),4),ru(100*float(v['cv_rmse_with']),4),v['days_improved']+' из 38'])
table(194,['Модель','Без волн 3 и 4','С волнами','Дней с выигрышем'],rows,[9,282,368,498],22)
legendtext(304,'По очереди исключали каждую дату и предсказывали изменения внутри неё. Доля отбора помогает, но содержит то же число циклов, на которое делится число светлых исходов. Эта связь сама по себе не объясняет причину изменения результата.')
sec(375,'Двое часов на иттербии-171. Ошибка в мГц')
data=[r for r in csvs('transfer') if r['solar_removed']=='2']
table(393,['Обучение и проверка','Без волн 3 и 4','С волнами'],[[name,ru(v['base_mHz'],3),ru(v['full_mHz'],3)] for name,v in zip(['Через перерыв в 63,83 суток','Из первой половины поздней серии во вторую','Обратный перенос внутри поздней серии'],data)],[9,396,498],22)
legendtext(503,'В первом случае проверяли 94 точки по остальным 2 332. Затем сравнили два отрезка по 1 166 точек. Небольшой выигрыш через перерыв не повторился на равных отрезках.')
sec(569,'Перт. Ошибка для двух резонаторов в нГц')
data=[v for v in csvs('cavity_cv') if v['pair']=='all' and v['time_blocks']=='2' and v['weights']=='invvar' and v['reference']=='sidereal']
assert len(data)==4
table(586,['Контроль','Нулевой прогноз','Звёздный','Солнечный','Обе волны'],[['Два отрезка']+[ru(r['heldout_rms_nHz'],2) for r in data]],[9,219,310,406,498],23)
legendtext(653,'По 191 окну оценок проверили только первые две звёздные гармоники. Перерыв между сериями составил 46,4 суток. Знак сводного среднего авторов воспроизвести не удалось. Общая смена знака не меняет ошибки переноса.')
src(734,'Контроль прибора  /  SERVO.md','SERVO.md')
src(754,'Сравнение часов  /  TRANSFER.md','TRANSFER.md')
src(774,'Проверка резонаторов  /  CAVITY.md','CAVITY.md')
c.showPage()

top(4,'21     /     РАСЧЁТ БУДУЩЕГО ОПЫТА','В какие дни повторять измерения')
para(106,'Это расчёт для будущих наблюдений. Если повторить серию в те же часы и вычесть первую запись из второй, стабильная суточная помеха сократится. Для звёздной волны разность зависит от интервала между сериями.',10.6,15)
sec(177,'Насколько изменится волна с единичной амплитудой')
s=csvs('bands_schedule')[:182]
panel(222,146,(0,182),(0,2),[0,30,60,90,120,150,180],[0,.5,1,1.5,2],['Амплитуда разности','Интервал между двумя сериями, сутки'],[(label,cl,[(0,0)]+[(int(m['gap_days']),float(m[k])) for m in s],False) for k,label,cl in [('gain3','Третья',teal),('gain4','Четвёртая',rust)]])
legendtext(425,'Через 90 суток четвёртая гармоника почти повторяет исходную фазу. При вычитании останется 0,09 от амплитуды одной волны. Среди интервалов до 182 суток обе гармоники лучше всего сохраняются вместе при шаге 52 суток.')
sec(494,'Если поле вращается вокруг полярной оси Земли')
po=csvs('polar')
rows=[]
for label,r,d in [('Одна серия',0,0),('Разность двух серий',1,47),('Три серии с весами 1, −2, 1',2,47)]:
 u=next(v for v in po if int(v['order'])==r and int(v['delay_d'])==d)
 rows.append([label,str(d) if d else '—',ru(u['theta_deg'])+'°',ru(u['min_gain_over_noise'],5)])
table(514,['Фазовое измерение','Шаг, сутки','Наклон поля','Отклик с учётом шума'],rows,[9,252,350,498],22)
legendtext(622,'Оптимизируем меньший отклик среди всех ориентаций куба с учётом накопления фазы и усиления шума. Отклик нормирован на отношение силы эффекта к частоте вращения. Шум каждой серии считается независимым и одинаковым.')
note(680,'Вариант для проверки — дни 0, 47 и 94','Три серии устраняют также линейный дрейф суточной помехи. Произвольные сезонные изменения могут имитировать сигнал. Эти расчёты не устанавливают существование пространственной сетки.',84)
src(784,'Геометрия и допущения  /  POLAR.md','POLAR.md')
pairs_url=base.replace('tree','blob')+'/PAIRS.md'
text(277,784,'413 пар с интервалом 47 суток  /  PAIRS.md',8.6,'R',teal)
c.linkURL(pairs_url,(277,H-787,489,H-774),relative=0)
c.save()
