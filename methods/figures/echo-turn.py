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
c=canvas.Canvas('reports/echo-turn.pdf',pagesize=A4)
c.setTitle('Что видно при повороте поля');c.setAuthor('Ретроспективный анализ • 17.12.2026')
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
 text(L,817,'17 декабря 2026 г.     /     Управляемый поворот оси квантования',8.3,'R',mid)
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
 return list(csv.DictReader(open('echo-turn/'+('data' if raw else 'results')+'/'+name+'.csv')))
def ru(v,nd=2):
 return f'{float(v):,.{nd}f}'.replace(',',' ').replace('.',',')
base='https://github.com/Eljah/quantumzirak/tree/main/echo-turn'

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
top(1,'17     /     ДВА ИОНА КАЛЬЦИЯ','Что видно при повороте магнитного поля')
para(108,'В опыте Roos и соавторов магнитное поле поворачивали вокруг двух запутанных ионов кальция. Обычный квадрупольный сдвиг даёт две волны за оборот. Проверим, нужна ли для описания измерений ещё одна компонента с четырьмя волнами за оборот.')
sec(179,'Семь точек на одной дуге')
fit=csvs('ion_fit')[0]
scan=csvs('ion_scan')
def basefit(t):
 return float(fit['base_offset_Hz'])+float(fit['base_cos2_Hz'])*math.cos(math.radians(2*t))+float(fit['base_sin2_Hz'])*math.sin(math.radians(2*t))
series=[(d,basefit(d)) for d in range(121)]
panel(223,152,[0,120],[-50,75],range(0,121,20),[-40,-20,0,20,40,60],
      ['Частотный контраст, Гц','Угол поля по шкале рисунка, градусы'],
      [('Квадрупольная модель',teal,series,False)],0)
for r in scan:
 x=L+36+float(r['angle_deg'])*(A-46)/120
 y=375-(float(r['frequency_Hz'])+50)*152/125
 dot(x,y,3.2,rust)
dot(L+175,203,2.7,rust)
text(L+181,206,'Точки опыта',8.6,'B',rust)
legendtext(430,'Центры семи маркеров восстановлены по векторному рисунку 3а. Пять измерений приходятся на первые 28°. По основной модели максимум находится при 26,90°. Контраст двух ветвей состояния нечувствителен к общему сдвигу всех магнитных подуровней.')
sec(500,'Улучшает ли подгонку четвёртая гармоника?')
table(520,['Модель','Параметры','Остаточные степени свободы','Сумма квадратов, Гц²'],
 [['Две волны','3','4',ru(fit['rss2_Hz2'],4)],['Две и четыре','5','2',ru(fit['rss24_Hz2'],4)]],
 [9,183,367,498],23)
para(614,'Амплитуда второй гармоники в простой модели равна 55,40 Гц. В расширенной модели амплитуда четвёртой равна 0,506 Гц. При исключении по одной точке оценка четвёртой меняется от 0,34 до 3,79 Гц.')
note(674,'Основная проверка дала p = 0,555','Для двух новых коэффициентов F(2, 2) = 0,803 при равных весах и независимом нормальном шуме одинаковой дисперсии. Двух степеней свободы мало для точной оценки шума. Устойчивого свидетельства четвёртой гармоники нет.',86)
src(782,'План, исходная статья, оцифровка и все варианты подгонки  /  ION.md','ION.md')
c.showPage()

top(2,'17     /     ПРОВЕРКА ПОМЕХ','Два объяснения одной кривой')
para(110,'Кроме физического вклада с четырьмя волнами за оборот проверим другой вариант. Поле чуть сильнее вдоль одной оси катушек и слабее вдоль другой. Тогда угол поля отличается от заданного. Обычный квадрупольный сдвиг тоже создаст четвёртую гармонику.')
sec(182,'Какого искажения достаточно в расчётном примере')
coil=csvs('coil_summary')[0]
u,v=map(float,[coil['q_re'],coil['q_im']])
def change(d):
 t=math.radians(d); x=math.cos(t);y=math.sin(t)
 return math.degrees(math.atan2(v*x+(1+u)*y,(1-u)*x+v*y)-t)
panel(227,125,[0,120],[-.6,.6],range(0,121,20),[-.6,-.3,0,.3,.6],
       ['Ошибка направления, градусы','Заданный угол, градусы'],
       [('Пример искажения',rust,[(t,change(t)) for t in range(121)],False)])
for r in scan:
 d=float(r['angle_deg']);dot(L+36+d*(A-46)/120,352-(change(d)+.6)*125/1.2,2.6,nav)
legendtext(405,'Точки показывают расчёт сдвига для семи углов. При отклонении до 0,524° две кривые на всём обороте расходятся менее чем на 0,0047 Гц. Авторы калибровали токи по зеемановскому расщеплению. График не измеряет ошибку их установки.')
src(458,'Формула для произвольной фазы и проверка на 1 024 углах  /  COILS.md','COILS.md')
sec(500,'Куда добавить два измерения')
z=[r for r in csvs('ion_design') if r['added']=='2']
table(519,['Допустимые положения','Лучшая пара','Худшая ошибка / σ','Выигрыш'],
 [[k,r['first_deg'].split('.')[0]+'° и '+r['second_deg'].split('.')[0]+'°' if j else '13,94° и 27,90°',ru(r['after_per_sigma'],3),ru(r['gain_vs_before'])+'×']
  for j,(k,r) in enumerate(zip(['Повтор прежних точек','Дуга от 0 до 117°','Вся плоскость'],z))],[9,263,408,498],23,2)
legendtext(635,'За единицу принята стандартная ошибка одного измерения. Сравниваем наибольшую ошибку проекции четвёртой гармоники по всем возможным фазам с ошибкой на семи исходных углах.')
note(677,'Геометрия измерения и точность задания угла','Перебор целых углов даёт выигрыш в 5,34 раза, если доступны 96° и 141°. Контроль направления поля всё равно нужен. В новом опыте полезно менять электрический градиент и сравнивать отклик при одинаковых траекториях поля.',86)
src(783,'Перебор положений и сопоставление с простыми повторами  /  ion_design.csv','results/ion_design.csv')
c.showPage()
top(3,'17     /     КОНУС ВРАЩЕНИЯ','Как избежать слепых направлений')
para(107,'В пробной модели частота зависит от суммы четвёртых степеней проекций направления поля на оси куба. Коэффициент g задаёт масштаб частотного отклика. Поворот в одной плоскости может скрыть его, если нормаль совпадёт с пространственной диагональю куба.')
sec(177,'Измерить весь оборот с наклонённым полем')
c0=csvs('cone_gain')
g=[(float(r['theta_deg']),float(r['gmin'])) for r in c0 if r['case']=='integer']
b=[(float(r['theta_deg']),float(r['gmin_box16'])) for r in c0 if r['case']=='integer']
panel(224,148,[0,90],[0,.18],range(0,91,15),[0,.04,.08,.12,.16],
 ['Минимальная чувствительность','Угол между полем и осью вращения, градусы'],
 [('16 точек',teal,g,False),('16 секторов',rust,b,False)],2)
for r,lab,w in zip(c0[-2:],['54,74°','78,75°'],[0,0]):
 x=L+36+float(r['theta_deg'])*(A-46)/90
 y=372-float(r['gmin'])*148/.18
 ln(x,372,x,y,mid,.55,[2,2]);dot(x,y,2.9,teal)
 text(x-6,y-5,lab,8.8,'B',nav,'r')
legendtext(423,'На каждой вертикали взята худшая ориентация куба. Величина на графике — общая норма третьей и четвёртой гармоник в долях |g|. В точках измеряем отдельные положения, в секторах усредняем по соответствующей части оборота.')
sec(488,'Что сохраняется в архиве и что нужно записать')
para(513,'В опыте Lange и соавторов с ионом иттербия поле вращалось при магическом угле 54,74°. Усреднение за оборот подавляет квадрупольный сдвиг. В таблице остались три средних значения для трёх осей. При одном возможном повороте куба все три вклада могут исчезнуть одновременно.')
para(591,'Для 16 независимых отсчётов с равным шумом наибольшая гарантированная чувствительность достигается при 78,75°. Для средних по 16 равным секторам она максимальна при 79,25°. В обоих случаях нужно сохранить угловую зависимость.')
note(666,'Цена увеличения чувствительности','По сравнению с магическим углом чувствительность в худшем случае возрастает в 2,08 раза. В среднем за оборот появляется квадрупольный фон. Расчёт предполагает точную траекторию поля и устойчивость фона. Это прогноз для нового измерения.',91)
src(781,'Аналитическое доказательство, режимы накопления и сверка с таблицей иттербия  /  CONE.md','CONE.md')
c.showPage()

top(4,'17     /     КОНТРОЛЬНЫЕ ОПЫТЫ','Что показывает форма резонанса')
para(106,'В опыте Zhang и соавторов поле 30 мкТл поворачивали относительно паров рубидия. На четырёх картах восстановили 7 680 цветовых ячеек. Для каждого угла оценили центр тяжести линии. По остальным углам предсказывали его положение на пропущенном угле.')
sec(178,'Среднеквадратичная ошибка прогноза')
rows=[r for r in csvs('spin_fits') if r['power']=='2' and r['background']=='2']
table(198,['Тип линии и панель','Вторая, Гц','Вторая и четвёртая, Гц','Прогноз'],
 [[label,ru(r['cv_base'],3),ru(r['cv_plus4'],3),('Лучше' if float(r['cv_plus4'])<float(r['cv_base']) else 'Хуже')]
  for label,r in zip(['Одиночная, a','Одиночная, b','Два пика, c','Два пика, d'],rows)],[9,245,411,498],23)
legendtext(336,'При чётной угловой модели выигрыш есть только у перекрывающихся пиков. При изменении весов в оценке центра панели d амплитуда четвёртой гармоники меняется с 1,55 до 3,83 Гц. Отличить сдвиг перехода от изменения формы линии по этой оценке нельзя.')
src(392,'Карты спектров и контроль на трёх полных оборотах датчика  /  SPIN.md','SPIN.md')
sec(437,'Какие компоненты теряются при вычитании')
para(463,'Перт. У пары одинаковых взаимно перпендикулярных резонаторов четыре волны за оборот стола совпадают по фазе. В разности они исчезают. Вторая гармоника стола сохраняет информацию о звёздных частотах. Минимальное p с поправкой на четыре оценки составляет 0,3724.')
para(536,'Токио. В оптическом кольце сравнивали два встречных направления. Любой одинаковый для встречных лучей сдвиг сокращается. Этот опыт служит контролем для нечётных зависимостей и не ограничивает рассматриваемый чётный закон.')
src(596,'Проекции на вращающемся столе и калибровка по опубликованным коэффициентам  /  QUARTZ.md','QUARTZ.md')
note(642,'Что удалось установить','Надёжных признаков кубической анизотропии в проверенных данных нет. Рассчитаны условия, при которых новый опыт чувствителен ко всем ориентациям. Чтобы связать сигнал с небесной системой осей, нужно предсказать его фазу при другом положении лаборатории. Размер решётки и интерпретацию квантового измерения эти тесты не определяют.',113)
link(783,'Исходные таблицы, расчёты на Java, независимые проверки и архив  /  QuantumZirak',base)
c.showPage()
c.save()
