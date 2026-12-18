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
c=canvas.Canvas('reports/echo-pair.pdf',pagesize=A4)
c.setTitle('Хэнфорд и Ливингстон • одна задержка');c.setAuthor('Ретроспективный анализ • 18.12.2026')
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
 text(L,817,'18 декабря 2026 г.     /     Хэнфорд и Ливингстон • одна задержка',8.3,'R',mid)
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
 return list(csv.DictReader(open('echo-pair/'+('data' if raw else 'results')+'/'+name+'.csv')))
def ru(v,nd=2):
 return f'{float(v):,.{nd}f}'.replace(',',' ').replace('.',',')
base='https://github.com/Eljah/quantumzirak/tree/main/echo-pair'

def note(y,t,s,h=83):
 rect(L,y,A,h,'#E3F2EE')
 text(L+13,y+21,t,11.6,'B',teal)
 end=para(y+39,s,9.8,14,A-25,L+13)
 assert end<y+h+9,(end,y+h)

base=base.replace('/tree/','/blob/')
def file(name):return base+'/'+name
def mark(x,y,r,cl):
 c.setFillColor(col(cl));c.circle(x,H-y,r,fill=1,stroke=0)
def choose(items,**kw):
 return next(r for r in items if all(r[k]==v for k,v in kw.items()))
def sign(x,d=3):
 x=float(x)
 return ('+' if x>0 else '−' if x<0 else '')+ru(abs(x),d)
def val(x):return sign(float(x)*1000)
def heading(x,y,s,cl):
 mark(x,y-3,3,cl);text(x+8,y,s,8.8,'B',cl)
def rows(path):
 return list(csv.DictReader(open('echo-pair/'+path+'.csv')))
def axis(x1,x2,y1,y2,lim,step):
 dx=(x2-x1)/(2*lim)
 def coord(v):return x1+(lim+float(v))*dx
 for i in range(-round(lim/step),round(lim/step)+1):
  v=i*step
  x=coord(v)
  ln(x,y1,x,y2,nav if i==0 else line,.8 if i==0 else .45)
  text(x,y2+14,sign(v,1),8.4,'R',mid,'c')
 return coord
alt='#485D98'
allg=csvs('groups'); dates=csvs('dates'); tests=csvs('tests'); past=csvs('history_noise')
months=[r for r in allg if r['group']=='month']
labels=['Июль 2017','Июнь 2019','Сентябрь 2019','Декабрь 2019','Февраль 2020','Июль 2023']
main=allg[0];est=float(main['lag']);se=float(main['day_jackknife_se'])
n=int(main['blocks']);h,r=divmod(30*n,3600);m,s=divmod(r,60)
interval=val(est-2.04523*se)+' … '+val(est+2.04523*se)
top(1,'29   /   ПРОВЕРКА НА ДРУГИХ ДАТАХ','Повторилась ли связь в LIGO?')
para(108,'В апреле 2019 года два фрагмента данных дали похожие оценки. По записям ещё за шесть месяцев проверили один прогноз. Мощность шума в Ливингстоне должна расти на 1,701 мс раньше, чем в Хэнфорде. Знак и время зафиксировали до расчёта.')
rect(L,164,A,65,'#E3F2EE')
for x,title,number in [(L+13,'Общая корреляция',sign(est,6)),(L+199,'Одностороннее p',ru(tests[0]['p'],5)),(L+354,'Время после отбора',f'{h} ч {m:02d} мин {s:02d} с')]:
 text(x,186,title,9,'R',mid);text(x,212,number,14.7,'B',teal)
sec(264,'Как менялся результат между месяцами')
para(285,'Все значения ниже умножены на 1000. В каждой новой выборке пять разных дат. Апрель показан отдельно. Размер маркера обозначает тип оценки.',9.4,14,cl=mid)
heading(L+4,325,'День','#7895A5');heading(L+98,325,'Оценка за месяц',teal);heading(L+271,325,'Два исходных набора',rust)
scale=max(1,math.ceil(2*max(abs(float(t['lag'])*1000) for t in dates))/2)
x=axis(197,460,345,615,scale,1 if scale>=2 else .5)
for i,(name,row) in enumerate(zip(labels,months)):
 y=364+i*34
 text(L,y+3,name,10.2,'B')
 day=[float(d['lag'])*1000 for d in dates if d['name'].startswith(row['name'])]
 assert len(day)==5
 for j,v in enumerate(day):mark(x(v),y+(j-2)*3,2.6,'#7895A5')
 mark(x(float(row['lag'])*1000),y,5.4,teal)
 text(B,y+4,val(row['lag']),10.2,'B',teal,'r')
ln(L,556,B,556,mid)
for i,row in enumerate(past):
 y=575+29*i
 text(L,y+3,['5–6 апреля 2019','7–8 апреля 2019'][i],9.7,'B',rust)
 mark(x(float(row['lag'])*1000),y,4.8,rust)
 text(B,y+3,val(row['lag']),10.2,'B',rust,'r')
para(652,f'Единица анализа — блок продолжительностью 30 с. Всего отобрано {n} блоков. При исключении дат по одной приближённый 95%-й интервал для общей корреляции × 1000 равен {interval}. Оценка предполагает независимость дат.',9.3,13.6,cl=mid)
note(705,'Проверка не подтвердила апрельский прогноз','На новых датах заданный сдвиг не дал значимой положительной связи. Из близости двух прежних оценок нельзя заключить, что задержка стабильна.',66)
link(788,'Заранее опубликованный план     /     PLAN.md',file('PLAN.md'))
c.showPage()

top(2,'29   /   КОНТРОЛЬ ЗАДЕРЖКИ','Имеет ли значение порядок прихода?')
para(108,'Сравнили один и тот же набор блоков при трёх вариантах совмещения. В первом раньше Ливингстон, во втором изменения одновременны, в третьем раньше Хэнфорд. Фильтр и веса блоков одинаковы.')
sec(178,'Средняя корреляция × 1000')
rr=[r for r in allg if r['group']=='run']+[main]
table(195,['Период','Блоки','−1,701 мс','0 мс','+1,701 мс'],[[r['name'] if i<4 else 'Все данные',r['blocks'],val(r['lag']),val(r['zero']),val(r['reverse'])] for i,r in enumerate(rr)],[9,166,279,381,500],23,4)
sec(371,'Где оценки находятся относительно случайного фона')
para(392,'Точка — результат по записям, отрезок — центральные 95% результатов при случайных сдвигах. Для разностей оба варианта используют один сдвиг в каждом повторе. Единицы те же, что в таблице.',9.4,14,cl=mid)
x=axis(221,453,446,565,.6,.3)
for j,r in enumerate(tests[:3]):
 y=467+39*j
 text(L,y+3,['Заданный лаг','Превышение над нулём¹','Над обратным лагом'][j],9.4,'B')
 ln(x(float(r['null025'])*1000),y,x(float(r['null975'])*1000),y,'#92AFBD',4.5)
 mark(x(float(r['observed'])*1000),y,4.6,teal)
 text(B,y+3,'p = '+ru(r['p'],5),9.1,'B',mid,'r')
para(606,'¹ Здесь ноль означает одновременное совмещение двух рядов. Фон рассчитан по 99 999 сдвигам на целое число секунд с сохранением структуры ряда внутри каждой секунды. Группы по 256 с сдвигались независимо.',9.4,13.8,cl=mid)
para(660,'При более длинных группах в 4096 с основная проверка даёт p = '+ru(tests[3]['p'],5)+'. Этот дополнительный расчёт проверяет чувствительность к выбору длины группы.',9.4,13.8,cl=mid)
note(706,'В чём ограничение метода','По одному сдвигу между двумя обсерваториями нельзя определить скорость или направление источника. Требовалась положительная связь, превосходящая оба контроля.',66)
link(788,'Результаты тестов     /     tests.csv',file('results/tests.csv'))
c.showPage()

top(3,'29   /   ТОЧНОСТЬ И ФИЛЬТРЫ','Что означали апрельские 3,7%')
para(109,'Коэффициенты апреля различались примерно на 3,7% от их среднего. Это арифметическая близость двух чисел. Для оценки её смысла нужно сравнить разность с обычными колебаниями при случайном совмещении записей.')
sec(183,'Обе оценки получены на коротких записях')
table(201,['Выборка','Блоки','Оценка × 1000','Разброс × 1000'],[[name,r['blocks'],val(r['lag']),ru(1000*float(r['slide_sd']),3)] for name,r in zip(['5–6 апреля','7–8 апреля'],past)],[9,185,331,499],25)
diff=abs(float(past[0]['lag'])-float(past[1]['lag']))
para(300,f'Разность оценок равна {ru(diff,7)}. Для каждой выборки стандартное отклонение при сдвигах составляет около 0,00036. Апрель подсказал выбор пары и задержки. Его вклад в новый тест равен нулю.',9.6,14,cl=mid)
sec(370,'Новые данные при разных способах фильтрации')
para(393,'Средние при задержке −1,701 мс умножены на 1000. Полосу 1024–1408 Гц разделили на две части и независимо нормировали каждую. Сумма коэффициентов не обязана совпадать с результатом для всей полосы.',9.4,14,cl=mid)
table(448,['Период','Основной','Пять линий','1024–1216','1216–1408'],[[r['name'] if i<4 else 'Все данные',*[val(r[k]) for k in ['lag','narrow','low','high']]] for i,r in enumerate(rr)],[9,170,284,392,500],23,4)
para(610,'Основной фильтр учитывает известные линии O3a. Более узкая маска убирает только пять частот. В O4a отдельно учли частоту имитации пульсара около 1387,40 Гц. Для этого периода оценка × 1000 изменилась с '+val(rr[3]['lag'])+' до '+val(rr[3]['cw'])+'.',9.5,14,cl=mid)
leave=[float(r['lag']) for r in csvs('omit')]
note(690,'Что даёт исключение каждого месяца','Если убирать по одному месяцу, средняя корреляция × 1000 остаётся в пределах от '+val(min(leave))+' до '+val(max(leave))+'. Все варианты показаны для оценки устойчивости. Для решения использован заранее заданный фильтр.',80)
link(788,'Обработка и формулы     /     METHOD.md',file('METHOD.md'))
c.showPage()

top(4,'29   /   КОНТРОЛЬНЫЕ КАНАЛЫ','Что приборы видят одновременно')
para(108,'По 264 служебным файлам сравнили изменения уровней за 30 с. Взяли по восемь отрезков на каждую пару файлов, отдельно ранжировали уровни внутри пары. Так мы учитываем различие шкал приборов.')
sec(173,'Магнитный фон в полосе 128–512 Гц')
para(195,'По вертикали — средняя ранговая корреляция двух магнитометров. В 20 новых интервалах O3 коэффициент при совмещении по GPS положителен в каждом интервале.',9.5,14,cl=mid)
al=choose(rows('environment/alignment'),group='new_O3',channel='mag128_512')
for v in [-.2,0,.2,.4,.6,.8]:
 y=347-130*v
 ln(L+42,y,B,y,mid if v==0 else line)
 text(L+34,y+3,sign(v,1),8.3,'R',mid,'r')
for j,(key,title) in enumerate([('mean_rho_H_later','L1 на 32 с раньше'),('mean_rho','Один блок GPS'),('mean_rho_H_earlier','L1 на 32 с позже')]):
 v=float(al[key]);x=L+115+j*154
 rect(x-31,347-max(v*130,0),62,abs(130*v),teal if j==1 else '#7492A6')
 text(x,347-v*130+(-6 if v>0 else 13),sign(v),9.4,'B',nav,'c')
 text(x,392,title,9,'R',mid,'c')
matched=choose(csvs('monitors'),group='O3_new',channel='mag128_512')
para(420,'В '+matched['blocks']+' пригодных блоках рост магнитного фона почти не связан с усилением корреляции между интерферометрами. Средний коэффициент Спирмена равен '+sign(matched['mean_joint'])+'. Датчики рассчитаны на частоты до 1000 Гц. Помехи выше этой границы остаются возможными.',9.6,14,cl=mid)
sec(488,'Общая помеха системы времени в O4a')
duo=choose(rows('timing/duotone'),group='run',label='O4a')
para(510,'Измерили квадрат модуля когерентности исходных сигналов на двух частотах DuoTone, синхронизированных по GPS. Это отдельная проверка устойчивости фазы вдали от основной полосы.',9.5,14,cl=mid)
for i,(key,title) in enumerate([('msc960','960 Гц'),('msc961','961 Гц'),('median_adjacent','Соседние частоты¹')]):
 v=float(duo[key]);y=566+28*i
 text(L,y+3,title,9.4,'B')
 rect(185,y-6,291,11,pale);rect(185,y-6,291*v/.4,11,alt if i!=2 else mid)
 text(B,y+3,ru(v,5),9.6,'B',nav,'r')
para(653,'¹ Медиана 12 соседних точек. На всех пяти датах июля 2023 года каждая из двух основных линий превышала все 12 соседних значений. По этой величине нельзя восстановить задержку.',9.3,13.6,cl=mid)
note(703,'Что остаётся неизвестным','Связь магнитометров и следы синхронизации показывают два примера общего фона. Причина апрельской оценки по ним не установлена. Судить о свойствах вакуума по этому опыту нельзя.',69)
link(788,'Служебные каналы     /     ENVIRONMENT.md',file('environment/ENVIRONMENT.md'))
c.showPage();c.save()
