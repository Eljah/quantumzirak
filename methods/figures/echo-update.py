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
c=canvas.Canvas('reports/echo-update.pdf',pagesize=A4)
c.setTitle('Слабые измерения и конечный исход');c.setAuthor('Ретроспективный анализ • 17.12.2026')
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
 text(L,817,'17 декабря 2026 г.     /     Слабые измерения и конечный исход',8.3,'R',mid)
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
 return list(csv.DictReader(open('echo-update/'+('data' if raw else 'results')+'/'+name+'.csv')))
def ru(v,nd=2):
 return f'{float(v):,.{nd}f}'.replace(',',' ').replace('.',',')
base='https://github.com/Eljah/quantumzirak/tree/main/echo-update'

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
top(1,'24     /     БЕРКЛИ','Когда важен порядок отсчётов')
para(108,'В опыте Koolstra и соавторов напряжение с выхода резонатора записывали до сильного измерения кубита. Из 445 691 запуска на 222 796 оценили временные веса сигнала. На остальных сравнили прогнозы конечного бита с сохранением порядка отсчётов и после сложения сигналов внутри блоков по 320 нс.',10.3,15)
sec(190,'Средний квадрат ошибки на отложенных запусках')
a=[r for r in csvs('qnl_summary') if r['axis']=='all' and r['variant']=='main']
def get(file,model):return [r for r in a if r['file']==file and r['model']==model]
modes=[('slow','Медленный'),('middle','Средний'),('fast','Быстрый'),('all','Все вместе')]
rows=[]
for file,lab in modes:
 u=get(file,'dct10')[0];v=min(get(file,'block320'),key=lambda r:float(r['mse']))
 rows.append([lab,ru(u['n'],0),ru(get(file,'mean')[0]['mse'],6),ru(v['mse'],6),ru(u['mse'],6)])
table(206,['Вращение','Запусков','Без сигнала','Блоки 320 нс','Плавные веса'],rows,[9,208,304,406,498],22,3,9.4)
legendtext(337,'В каждой строке взят лучший сдвиг границ блоков для этой выборки. Меньшая ошибка означает более точный прогноз. Без сигнала используем средний исход для той же длительности и оси.')
panel(406,118,(0,280),(-.25,2),range(0,281,40),[0,.5,1,1.5,2],['Потеря точности, MSE × 1 000','Сдвиг границ относительно начала окна, нс'],[(lab,cl,[(int(r['offset_ns']),1000*float(r['minus_dct10'])) for r in get(file,'block320')],True) for (file,lab),cl in zip(modes[:3],[mid,teal,rust])])
para(580,'На общей выборке плавные веса выигрывают при всех восьми сдвигах. Максимальное одностороннее p = 0,0001 при 9 999 сменах знаков по 63 группам. Расчёт предполагает независимость групп и симметрию разностей при отсутствии эффекта.',9.8,14)
note(642,'Что меняется вместе с возбуждением','По конечным битам в двух быстрых режимах оценены частоты 1,530 и 2,516 МГц. Шесть коэффициентов на пару «режим и ось» с частотой своего режима дают общую ошибку 0,231279 на этих режимах. С единой частотой она равна 0,232087, с переставленными частотами 0,233546.',90)
src(760,'Выборка, модель и контроль на искусственных данных  /  QNL.md','QNL.md')
src(780,'Как связаны частота Раби и польза временных весов  /  RABI.md','RABI.md')
c.showPage()

top(2,'24     /     ОБРАТНАЯ СВЯЗЬ','Сколько кубитов удаётся вернуть в G')
para(108,'В опыте Minev и соавторов пауза без новых щелчков детектора служила сигналом для коррекции. Для одинаковой длительности паузы ко всем отобранным системам применяли один поворот между уровнями G и D. В других сериях восстанавливали состояние перед коррекцией.',10.3,15)
sec(192,'Возврат в основное состояние G при включённом возбуждении')
a=csvs('minev_bounds')
panel(236,155,(.8,9),(48,101),[1,2,3,4,5,6,7,8,9],[50,60,70,80,90,100],['Вероятность, %','Время после последнего щелчка детектора, мкс'],[(lab,cl,[(float(r['t_us']),float(r[k])*100) for r in a if r['drive']=='on'],d) for k,lab,cl,d in [('diag_ceiling','Предел без фазы',rust,False),('unitary_ceiling','По томографии',mid,False),('pg','Измерено',teal,True)]],0)
para(449,'Если относительная фаза полностью потеряна, общий поворот может вернуть в G максимум долю более населённого уровня. В подпространстве G и D этот предел равен (1 + |Z|) / 2, где Z — разность нормированных населённостей. Сохранившаяся когерентность повышает предел.',10,14)
sec(524,'Когда населённости почти равны')
rows=[]
for mode,lab in [('on','Продолжается'),('off','Снято через 2 мкс')]:
 v=min((r for r in a if r['drive']==mode),key=lambda r:r['diag_ceiling'])
 rows.append([lab,ru(v['t_us'])]+[ru(float(v[k])*100)+'%' for k in ['diag_ceiling','unitary_ceiling','pg']])
table(539,['Возбуждение G–D','Пауза, мкс','Без фазы','По томографии','Измерено'],rows,[9,205,296,410,497],24,-1)
note(638,'Условия сравнения','Для расчёта нужны сравнимые населённости в двух сериях и отсутствие дополнительных сведений о каждом событии у контроллера. В трёх из 59 точек возврат выше оценки по томографии, максимум на 1,02 п. п. Это разные серии и оцифрованные графики.',93)
src(759,'Расчёт пределов, исходная статья и контроль с изменением фазы  /  MINEV.md','MINEV.md')
src(780,'Обе серии по времени  /  minev_bounds.csv','results/minev_bounds.csv')
c.showPage()

top(3,'24     /     ДВЕ ГИПОТЕЗЫ','Что можно узнать по второму исходу')
para(108,'В опыте Blok и соавторов слабое измерение ядерного спина в алмазе выполняли через соседний электронный спин. Три модели дают одинаковые вероятности первого результата. Чтобы их различить, исследователи меняли базис последующего измерения.',10.3,15)
sec(184,'Какая модель лучше воспроизводит 78 оценок')
a=csvs('blok_pred')
rows=[]
for key,lab in [('erased','Полная потеря фазы'),('random_projective','Случайное полное измерение или пропуск'),('partial','Частичное воздействие с сохранением когерентности')]:
 r=[v for v in a if v['model']==key]
 rows.append([lab,ru(math.sqrt(sum((float(i['weak'])-float(i['holdout']))**2 for i in r)/len(r)),3)])
table(200,['Что происходит при первом измерении','Ошибка RMSE'],rows,[9,497],24,2,9.4)
legendtext(319,'Ошибка указана в единицах модифицированного слабого значения. Для каждого из трёх углов взаимодействия чередующиеся точки по углу конечного базиса использовали для обучения и проверки, затем поменяли части местами.')
sec(402,'Меняется ли прогноз, если округлить вероятность')
para(428,'В опытах Campagne-Ibarcq, Ficheux и их соавторов сравнили 349 групп на девяти кривых. Для каждой группы учли её ширину, усреднив округлённую вероятность по равномерному распределению внутри интервала.',10.1,14)
a=csvs('huard_cv')
rows=[]
for b in [0,3,4,5,6]:
 v=next(r for r in a if r['mode']=='bars' and r['curve']=='all' and int(r['bits'])==b)
 rows.append(['Без округления' if not b else 'С шагом 1/'+str(2**b),ru(v['rmse_pp'],3)])
table(490,['Шаг перед сильным измерением','Взвешенная ошибка RMSE, п. п.'],rows,[9,497],21,0,9.5)
note(638,'Что позволяет разрешение графиков','Грубое округление до 1/16 ухудшает прогноз почти втрое. Шаг 1/64 по этим графикам уже трудно различить. Группы сформированы авторами с помощью модели восстановления состояния. Это ограничение проверки на опубликованных средних.',93)
src(759,'Ядерный спин в алмазе и контроль первого исхода  /  BLOK.md','BLOK.md')
src(780,'Группировка по состоянию кубита и шаг вероятности  /  HUARD.md','HUARD.md')
c.showPage()

top(4,'24     /     МЕХАНИЧЕСКИЙ РЕЗОНАТОР','Когда виден скачок числа фононов')
para(108,'Makihara и соавторы отслеживали чётность числа фононов с помощью кубита. На рисунке 4 статьи опубликованы три выбранные последовательности по 294 двоичных измерения. Сравним две оценки числа фононов. Первая использует все показания до текущего включительно, вторая учитывает и последующие.',10.3,15)
sec(184,'Два способа датировать один переход на примере записи A')
a=csvs('sound_paths')
panel(227,133,(30,70),(0,1),range(30,71,5),[0,.25,.5,.75,1],['Оценка P(один фонон)','Номер отсчёта от нуля, один интервал 11,728 мкс'],[(lab,cl,[(int(r['index']),float(r[k])) for r in a if r['panel']=='A' and 30<=int(r['index'])<=70],True) for k,lab,cl in [('forward_1','По ходу опыта',rust),('smoothed_1','Со всей записью',teal)]],2)
para(417,'При времени жизни 649 мкс последняя смена оценки сверху вниз через 0,5 в записи A приходится на отсчёты 53 и 44. В записях D и G разница равна шести отсчётам. Более ранняя оценка после обработки отражает доступность будущих показаний. Истинное время скачка неизвестно.',10,14)
sec(495,'Есть ли общие ступени на средней кривой')
a=[r for r in csvs('sound_steps') if r['skip']=='0' and r['block']=='29' and int(r['k']) in [1,2,8,16,32]]
rows=[['Экспонента' if r['k']=='1' else 'Раз в '+r['k']+' отсч.' ,ru(r['step_us'],1),ru(100*float(r['test_rmse']),3)] for r in a]
table(510,['Обновление модели','Интервал, мкс','Ошибка RMSE, п. п.'],rows,[9,319,497],20,-1,9.5)
legendtext(650,'Рисунок S6 даёт 294 средних значения. Отложены чередующиеся блоки по 29 точек. Ни в одном из 12 проверенных разбиений ступени с испытанным интервалом от пяти отсчётов не улучшили прогноз.')
para(706,'Полный архив из 8 447 записей оказался недоступен (HTTP 403). Три показательных примера не позволяют оценить распределение задержек. Эти тесты не устанавливают существование универсального такта или выбор интерпретации квантовой механики.',9.6,13.5,cl=mid)
src(778,'Статья, извлечение маркеров и ограничения  /  SOUND.md','SOUND.md')
c.showPage()
c.save()
