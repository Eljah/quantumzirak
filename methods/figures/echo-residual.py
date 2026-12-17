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
c=canvas.Canvas('reports/echo-residual.pdf',pagesize=A4)
c.setTitle('Поиск общей частоты в шести режимах');c.setAuthor('Ретроспективный анализ • 17.12.2026')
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
 text(L,817,'17 декабря 2026 г.     /     Поиск общей частоты в шести режимах',8.3,'R',mid)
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
 return list(csv.DictReader(open('echo-residual/'+('data' if raw else 'results')+'/'+name+'.csv')))
def ru(v,nd=2):
 return f'{float(v):,.{nd}f}'.replace(',',' ').replace('.',',')
base='https://github.com/Eljah/quantumzirak/tree/main/echo-residual'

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
def signed(x):
 return (('+' if x>0 else '')+ru(x,1)).replace('-','−')
def change(a):
 return sum(float(r['gain'])*int(r['n']) for r in a)/sum(int(r['n']) for r in a)
test=csvs('test')
main=[r for r in test if r['sample']=='main']
rabi={r['file']:float(r['f_mhz']) for r in csvs('rabi')}
scan=csvs('scan')
cand=float(main[0]['f_mhz'])
own=[r['file'] for r in scan if float(r['f_mhz'])==cand]
modes=own+[r['file'] for r in main if r['file'] not in own]
train={r['file']:float(r['train_gain'])*1e6 for r in scan if float(r['f_mhz'])==cand}
gains={r['file']:float(r['gain'])*1e6 for r in main}
assert len(modes)==6 and cand==9.25
top(1,'25     /     БЕРКЛИ','Повторилась ли частота 9,25 МГц?')
para(108,'После учёта вращения кубита мы искали общий ритм в связи между слабым сигналом и конечным битом. На первых трёх режимах возбуждения выбрали одну из 172 частот. Зафиксировали её и проверили прогноз на отложенных запусках шести режимов.',10.5,15)
sec(178,'На обучении выигрыш был, на проверке он исчез')
text(L,205,'Снижение средней квадратичной ошибки × 1 000 000',9,'B',mid)
x0=L+128;w=A-148
def X(x):return x0+w*(x+150)/250
for x in [-150,-100,-50,0,50,100]:
 ln(X(x),225,X(x),381,nav if x==0 else line,.7)
 text(X(x),396,str(x).replace('-','−'),8.3,'R',mid,'c')
for i,m in enumerate(own):
 y=244+55*i
 text(L,y+5,ru(rabi[m],3)+' МГц',10.5,'B')
 for v,dy,color in [(train[m],-11,teal),(gains[m],5,rust)]:
  rect(min(X(v),X(0)),y+dy,abs(X(v)-X(0)),11,color)
  text(X(v)+(5 if v>=0 else -5),y+dy+9,signed(v),9,'B',color,'l' if v>=0 else 'r')
for x,lab,colr in [(L+123,'Обучение',teal),(L+233,'Проверка',rust)]:
 rect(x,416,13,7,colr);text(x+19,423,lab,9,'B',colr)
legendtext(449,'Слева указана частота Раби кубита в каждом режиме. Положительные значения означают улучшение после добавления 9,25 МГц. В новых режимах искомую частоту сохранили, а веса оценили заново.')
sec(508,'Проверка на трёх дополнительных режимах')
rows=[]
for m in modes[3:]:
 a=next(r for r in main if r['file']==m)
 rows.append([ru(rabi[m],3),ru(a['n'],0),ru(a['base_mse'],6),ru(a['full_mse'],6),signed(gains[m])])
table(524,['Раби, МГц','Запусков','Без добавки','С 9,25 МГц','Выигрыш × 10⁶'],rows,[9,163,273,380,498],22,-1,9.4)
note(640,'На 552 037 отложенных запусках ошибка немного выросла','Общая ошибка выросла с 0,239357 до 0,239405. Ни в одном режиме кандидат не улучшил прогноз. Для положительного вывода по плану требовалось подтверждение во всех шести. Небольшое ухудшение ожидаемо, когда лишние веса подстраиваются под шум.',90)
src(758,'Заранее зафиксированный критерий  /  PLAN.md','PLAN.md')
src(779,'Шесть основных и две дополнительные проверки  /  test.csv','results/test.csv')
c.showPage()

top(2,'25     /     ЧАСТОТНЫЙ ПОИСК','Что видно во всём диапазоне?')
para(108,'В трёх исходных режимах лучшие частоты на обучении различались. Они равны 9,45, 10,05 и 7,70 МГц. Мы выбрали частоту, для которой наименьший выигрыш из трёх был максимален. Её период около 108 нс.',10.4,15)
sec(181,'Как был выбран кандидат')
freq=sorted({float(r['f_mhz']) for r in scan})
curve=[(float(r['f_mhz']),float(r['min_gain'])*1e6) for r in scan if r['file']==own[0]]
panel(221,110,(3,11.5),(0,60),range(3,12),[0,15,30,45,60],['Наименьший выигрыш на обучении × 1 000 000','Пробная частота, МГц'],[('Три исходных режима',teal,curve,False)],0)
xx=L+36+(A-46)*(cand-3)/8.5
yy=331-110*max(y for x,y in curve)/60
dot(xx,yy,3,rust);text(xx-8,yy-3,'9,25',9,'B',rust,'r')
sec(400,'Где дополнительная частота улучшила прогноз?')
profile=csvs('profile')
direction=csvs('direction')
for y,lab,color in [(426,'Улучшение',teal),(426,'Без улучшения','#F3CFBF')]:
 x=L+(260 if color==teal else 370);rect(x,y-8,11,8,color);text(x+16,y,lab,8.7,'B',mid)
text(L,426,'Частота Раби, МГц',8.7,'B',mid)
x0=L+86; dx=(A-93)/len(freq)
for i,m in enumerate(modes):
 y=442+21*i
 text(L,y+11,ru(rabi[m],3),9.2,'B')
 g={float(r['f_mhz']):float(r['gain']) for r in profile if r['file']==m}
 for j,f in enumerate(freq):
  rect(x0+dx*j,y,dx+.14,14,teal if g[f]>0 else '#F3CFBF')
for f in [3,4,5,6,7,8,9,10,11]:
 x=x0+dx*(freq.index(f)+.5)
 text(x,582,str(f),8.6,'R',mid,'c')
text((x0+B)/2,598,'Пробная частота, МГц',8.6,'R',mid,'c')
legendtext(620,'Один столбец соответствует одной частоте из сетки с шагом 0,05 МГц и дополнительной точкой 3,125 МГц. В этой части отчёта используются уже просмотренные проверочные данные.')
note(666,'Ни одна частота не улучшила прогноз даже в трёх режимах','Для 129 частот выигрыш отсутствовал во всех шести режимах. Ещё 39 частот улучшили прогноз в одном режиме и четыре в двух. Близкие частоты зависят друг от друга.',76)
src(763,'Как учитывали вращение и отбирали частоту  /  METHOD.md','METHOD.md')
src(782,'Оценки на шести режимах  /  profile.csv','results/profile.csv')
c.showPage()

top(3,'25     /     КОНТРОЛЬНЫЕ ПРОВЕРКИ','Влияют ли вес сигнала и отсчёт фазы?')
para(108,'Когда обученный прогноз слишком резко реагирует на напряжение, полезная поправка может ухудшить результат. Для каждой частоты мы разрешили уменьшить поправку независимо в каждом режиме. Её размер подобрали даже по самим проверочным ответам.',10.4,15)
sec(183,'В скольких режимах можно получить выигрыш')
a=[(f,sum(float(r['cross'])>0 for r in direction if float(r['f_mhz'])==f)) for f in freq]
panel(228,118,(3,11.5),(0,6.2),range(3,12),range(7),['Число режимов','Пробная частота, МГц'],[('После ослабления поправки',teal,a,False)],0)
legendtext(403,'При 8,25 МГц ослабленная добавка полезна в пяти режимах из шести. При 9,25 МГц она полезна в трёх. Подбор по ответам завышает возможности прогноза. Даже с такой свободой нет общего выигрыша.')
sec(471,'Зависит ли фаза от начала или конца возбуждения')
para(496,'При 5 МГц шаг длительности 200 нс равен полному периоду. Промежуточные длительности сдвигают фазу относительно начала на полпериода. Так можно различить две привязки. Для проверки отложены 106 204 запуска.',10,14)
a=csvs('anchor')
rows=[[ru(rabi[r['file']],3),ru(r['end_mse'],7),ru(r['start_mse'],7),ru(r['base_mse'],7)] for r in a if r['f_mhz']=='5' and (r['file']=='0.0171' or r['offset_ns']=='20')]
assert len(rows)==2
table(554,['Раби, МГц','Фаза от конца','Фаза от начала','Без добавки'],rows,[9,231,371,495],23,-1,9.5)
legendtext(646,'В строке 1,530 МГц учтено смещение сетки на 20 нс. Малое снижение ошибки при отсчёте от начала составляет всего 0,0000007 при стандартной ошибке 0,0000154.')
note(694,'При 10 МГц обе привязки совпадают','Сдвиг на 100 нс равен полному периоду, поэтому модели неразличимы.',62)
src(780,'Временные сетки, сравнение фаз и проверка сдвига  /  ANCHOR.md','ANCHOR.md')
c.showPage()

top(4,'25     /     ЧУВСТВИТЕЛЬНОСТЬ','Мог ли слабый сигнал остаться скрытым?')
para(108,'Да. К числовой метке добавили известную составляющую, зависящую от напряжения и гармоники заданной частоты. Для каждой величины добавки взяли три частоты и восемь фаз. В каждом из 144 примеров повторили весь поиск, включая выбор кандидата.',10.2,15)
sec(182,'Сколько примеров прошли проверку во всех шести режимах')
inj=csvs('injection')
def passes(f,rms):
 return sum(int(r['pass_all']) for r in inj if float(r['injected_mhz'])==f and float(r['rms'])==rms)
rows=[]
for v in sorted({float(r['rms']) for r in inj}):
 a=[passes(f,v) for f in (3.125,6.25,9.25)]
 rows.append([ru(v,4),*a,str(sum(a))+' из 24'])
table(202,['Величина RMS','3,125 МГц','6,25 МГц','9,25 МГц','Итого'],rows,[10,201,298,396,494],25,5,9.8)
legendtext(401,'RMS обозначает среднеквадратичную величину добавки на обучающих данных. В каждом частотном столбце максимум восемь примеров. Засчитывается выполнение исходного критерия во всех режимах. Точного совпадения частот не требовали.')
note(467,'Что означает эта шкала','К меткам 0 и 1 прибавлено число. Получившийся отклик может выйти за интервал от 0 до 1. Это проверка алгоритма на реальном шуме. Из 24 прохождений нельзя получить границу на изменение вероятности исхода или на физический шаг времени.',90)
sec(596,'Границы вывода')
para(621,'В записях одной лаборатории мы искали одну синусоидальную добавку в весах слабого сигнала. Её частота должна сохраняться при изменении вращения кубита. Проверка чувствительна только к эффектам, связанным с временем внутри отдельного опыта.',10.2,15)
para(695,'Случайная фаза от запуска к запуску, другой диапазон частот и нелинейная динамика остаются открытыми вопросами. Данные не позволяют выбрать между интерпретациями квантовой механики с одинаковыми предсказаниями.',10.2,15)
src(762,'Описание искусственного сигнала и контроля амплитуды  /  CONTROLS.md','CONTROLS.md')
src(782,'Все 144 проверки  /  injection.csv','results/injection.csv')
c.showPage()
c.save()
