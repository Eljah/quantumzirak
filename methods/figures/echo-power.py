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
c=canvas.Canvas('reports/echo-power.pdf',pagesize=A4)
c.setTitle('Слабое измерение при случайной фазе');c.setAuthor('Ретроспективный анализ • 17.12.2026')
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
 text(L,817,'17 декабря 2026 г.     /     Слабое измерение при случайной фазе',8.3,'R',mid)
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
 return list(csv.DictReader(open('echo-power/'+('data' if raw else 'results')+'/'+name+'.csv')))
def ru(v,nd=2):
 return f'{float(v):,.{nd}f}'.replace(',',' ').replace('.',',')
base='https://github.com/Eljah/quantumzirak/tree/main/echo-power'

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
def signed(v,nd=3):
 return ('+' if float(v)>0 else '')+ru(v,nd).replace('-','−')
def pcent(v):return signed(100*float(v))+'%'
top(1,'26     /     БЕРКЛИ','Общий пик не повторился')
para(108,'Если фаза колебания меняется от запуска к запуску, средний сигнал может исчезнуть. Поэтому мы измерили мощность внутри каждого запуска и только затем усреднили её. Использовали восемь архивных файлов по одному сверхпроводящему кубиту.',10.4,15)
sec(180,'При 5,078 МГц изменился знак контраста')
text(L,204,'Отклонение мощности от среднего двух соседних частот, %',9,'B',mid)
raw=csvs('power')
modes=['0.0014','0.0103','0.0171']
def contrast(m,part):
 return 100*float(next(r['contrast'] for r in raw if r['file']==m and r['split']==part and r['k']=='13'))
rabi={r['file']:r['f_mhz'] for r in csvs('rabi',True)}
def X(v):return L+104+(A-121)*(v+.6)/1.7
for v in [-.5,-.25,0,.25,.5,.75,1]:
 ln(X(v),224,X(v),379,nav if not v else line,.75)
 text(X(v),395,ru(v,2).replace('-','−'),8.4,'R',mid,'c')
for j,m in enumerate(modes):
 y=243+55*j
 text(L,y+6,ru(rabi[m],3)+' МГц',10,'B')
 for part,dy,cl in [('pick',-10,teal),('test',6,rust)]:
  v=contrast(m,part)
  rect(min(X(0),X(v)),y+dy,abs(X(v)-X(0)),11,cl)
  text(X(v)+(4 if v>0 else -4),y+dy+9,signed(v,2),8.7,'B',cl,'l' if v>0 else 'r')
for x,lab,cl in [(L+99,'Выбор частоты',teal),(L+272,'Проверка',rust)]:
 rect(x,413,12,8,cl);text(x+18,421,lab,9,'B',cl)
legendtext(447,'Слева указана частота Раби в каждом режиме. Одна из 22 частот выбрана на первых третях этих трёх серий. При проверке использовались другие запуски без нового поиска.')
sec(505,'Три дополнительных режима и выключенное возбуждение')
rows=[]
for r in csvs('candidate'):
 if r['file'] in modes or r['file']=='0.0029':continue
 lab=ru(rabi[r['file']],3)+' МГц' if r['prep']=='g' else 'Выключено, '+r['prep'].replace('-','−')
 rows.append([lab,ru(r['n'],0),pcent(r['contrast']),ru(100*float(r['se']),3)])
table(521,['Возбуждение','Проверено','Контраст','Станд. ошибка, п. п.'],rows,[9,232,352,497],20,-1,9.4)
note(662,'В шести основных режимах контраст составил −0,207%','Критерий требовал избытка мощности во всех шести режимах. Этого не произошло. Отрицательные значения сами по себе не дают оснований утверждать, что на этой частоте есть провал.',83)
src(762,'Данные, выбор интервала и все четыре контрольные серии  /  POWER.md','POWER.md')
src(781,'Заранее зафиксированный критерий  /  PLAN.md','PLAN.md')
c.showPage()

top(2,'26     /     КАНАЛЫ НАПРЯЖЕНИЯ','Что видно около 9 МГц')
para(108,'Связь между каналами I и Q занимает широкую полосу. Она есть и при выключенном возбуждении. График показывает нормированный модуль взаимного спектра. Величина 0 означает отсутствие линейной связи на частоте, 1 соответствует полной связи.',10.2,15)
data=csvs('spectrum')
def curve(m,p):
 return [(float(r['f_mhz']),float(r['coherency'])) for r in data if r['file']==m and r['prep']==p and r['split']=='test' and int(r['k'])>0]
panel(209,130,(0,12.5),(0,.09),range(0,13,2),[0,.02,.04,.06,.08],['Связь I и Q','Частота, МГц'],[(lab,col,curve(m,p),True) for m,p,lab,col in [('0.0000','+Y','Без возбуждения, +Y',mid),('0.0034','g','Раби 0,506 МГц',teal),('0.0171','g','Раби 2,516 МГц',rust)]],2)
legendtext(390,'По первой трети оставили только задержки от −80 до +80 нс. Так удалось предсказать комплексный взаимный спектр второй трети с относительной ошибкой по норме 9,6–14,9% в шести основных режимах.')
sec(459,'Один и тот же сигнал при разных шагах записи')
fold=csvs('fold')
def fpts(k):return [(float(r['f_mhz']),float(r[k])) for r in fold if 0<int(r['k'])<32]
panel(501,112,(0,12.5),(0,.30),range(0,13,2),[0,.1,.2,.3],['Связь I и Q','Частота, МГц'],[(lab,col,fpts(k),False) for k,lab,col in [('native','20 нс',nav),('pair','Пары по 40 нс',teal),('predicted','Прогноз для пар',rust)]],1)
note(669,'На 8,984 МГц связь меняется с 0,201 до 0,064','При усреднении соседних пар вклады от 8,984 и 16,016 МГц частично компенсируются. Прогноз по исходному спектру даёт 0,072. Здесь измерена связь каналов напряжения. Причина исходной корреляции в этих данных не установлена.',86)
src(779,'Как складываются вклады частот, проверка на 23 600 запусках  /  CHANNELS.md','CHANNELS.md')
c.showPage()

top(3,'26     /     ДВА УЧАСТКА ЗАПИСИ','Сохраняется ли фаза внутри запуска?')
para(108,'После просмотра первых двух частей записей мы выделили ещё две частоты. Для них отдельно задали проверку на последних третях. В этих записях сравнили ранний и поздний участки. Устойчивое колебание должно дать согласованную фазу после учёта прошедшего времени.',10.2,15)
sec(190,'Какие части слабого сигнала сравнивали')
x=L+1;w=(A-2)/64
for begin,count,lab,cl in [(0,24,'Ранний участок',teal),(24,16,'Пауза в расчёте',mid),(40,24,'Поздний участок',teal)]:
 for j in range(count):rect(x+w*(begin+j),213,w-1.1,29,cl if cl==teal else '#CCDCDF')
 text(x+(begin+count/2)*w,261,lab,9,'B',cl,'c')
 text(x+(begin+count/2)*w,277,ru(count*.04,2)+' мкс',9,'R',mid,'c')
legendtext(302,'Запись длиной 2,56 мкс заканчивается за 320 нс до конца наблюдения. Выполнено прямое сравнение фаз с общей осью времени. Мера согласия H лежит между −1 и 1. При совпадающем колебании она положительна.')
sec(384,'Проверка на 283 049 запусках в шести режимах')
a=[r for r in csvs('late') if r['p_joint']]
rows=[[ru(r['f_mhz'],5),pcent(r['contrast']),signed(float(r['phase']),6),ru(r['p_joint'],4)] for r in a]
table(401,['Частота, МГц','Контраст мощности','Согласие H','Совместное p'],rows,[10,248,378,497],24,-1)
legendtext(496,'Для каждой частоты нужны положительный контраст и положительное согласие фаз. Значение p учитывает обе метрики и поправку на две выбранные частоты.')
sec(569,'Что произошло с прежними кандидатами')
para(595,'В последней трети контрольных серий с подготовками +Y и −Y на 9,25 МГц мощность выше соседнего фона на 0,340%, а на 5,078 МГц на 0,384%. Обе особенности заслуживают оговорки. На этих частотах мы также просмотрели несколько других серий.',10.1,14)
note(663,'Связь между началом и концом не подтверждена','Для указанных контрольных пиков односторонние p по фазе равны 0,122 и 0,167. В основной выборке оба контраста мощности отрицательны. Эффект, общий для разных условий, по этим данным не установлен.',86)
src(768,'Сравнение раннего и позднего сигнала  /  LATE.md','LATE.md')
src(784,'Дополнительный план после просмотра первых двух частей  /  LATE_PLAN.md','LATE_PLAN.md')
c.showPage()

top(4,'26     /     КОНЕЧНОЕ ИЗМЕРЕНИЕ','Помогла ли мощность угадать исход?')
para(108,'На первых третях записей обучили линейный прогноз конечного бита. В нём уже учтено вращение кубита. Затем добавили мощности каналов и две составляющие их взаимного спектра. На последних третях сравнили средние квадраты ошибок.',10.4,15)
sec(184,'Ошибка прогноза на 283 049 запусках')
a=[r for r in csvs('outcome_summary') if r['target']=='bit']
rows=[['Без добавки',ru(a[0]['base_mse'],7),'—','—']]
labs={'clock320':'3,125 МГц','candidate':'5,078125 МГц','previous':'9,25 МГц','rabi':'Частота Раби','broadband':'Вся мощность'}
for r in a:
 rows.append([labs[r['model']],ru(r['full_mse'],7),signed(float(r['gain'])*1e6),r['positive_modes']+' из 6'])
table(203,['Добавка','Ошибка','Выигрыш × 10⁶','Режимов с выигрышем'],rows,[9,212,332,498],22,0,9.2)
legendtext(381,'Отрицательный выигрыш означает ухудшение прогноза. Небольшое среднее улучшение на собственной частоте Раби видно в пяти режимах. Она различается между сериями. Для общей частоты критерий не выполнен.')
sec(460,'Как проверить чувствительность метода')
para(486,'К исходному шуму добавили колебание на 6,25 МГц. Фаза для каждого запуска выбрана независимо. При амплитуде 2% от среднеквадратичного уровня двух каналов поиск пропустил внесённую линию, при 2,5% выбрал её и подтвердил в шести режимах.',10.1,14)
para(565,'Отдельно проверили, меняется ли периодически дисперсия напряжения. На 4,297 МГц знак избытка сохранился в трёх режимах из шести. Искусственная модуляция дисперсии на ±5% с частотой 6,25 МГц обнаружена во всех шести.',10.1,14)
note(649,'Что остаётся открытым','Искусственные сигналы показывают работу метода на конкретном шуме. Они не задают предел для физического такта. Более слабая связь, меняющаяся частота и другие формы зависимости могут остаться незамеченными.',87)
src(759,'Какие признаки проверены для конечного исхода  /  OUTCOME.md','OUTCOME.md')
src(780,'Проверка дисперсии с вычитанием гауссовского фона  /  VARIANCE.md','VARIANCE.md')
c.showPage()
c.save()
