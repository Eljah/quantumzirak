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
c=canvas.Canvas('reports/echo-scramble.pdf',pagesize=A4)
c.setTitle('Распределение информации и обратимость');c.setAuthor('Ретроспективный анализ • 16.12.2026')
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
 text(L,817,'16 декабря 2026 г.     /     Пересчёт по опубликованным данным',8.3,'R',mid)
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
 return list(csv.DictReader(open('echo-scramble/'+('data' if raw else 'results')+'/'+name+'.csv')))
def ru(v,nd=2):
 return f'{float(v):,.{nd}f}'.replace(',',' ').replace('.',',')
base='https://github.com/Eljah/quantumzirak/tree/main/echo-scramble'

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
def pct(a):return ru(100*float(a),1)+'%'
def span(x,x2,y,cl):
 ln(x,y,x2,y,cl,1.8);ln(x,y-4,x,y+4,cl,1.3);ln(x2,y-4,x2,y+4,cl,1.3)
def signed(x,n=3):return ('+' if float(x)>0 else '')+ru(x,n).replace('-','−')
def label(y,t):
 text(L,y,t,8.7,'B',mid)

top(1,'10     /     КВАНТОВЫЙ ДЕКОДЕР','Можно ли вернуть неизвестное состояние?')
para(111,'Если информация о кубите распределилась между несколькими частицами, измерение одной из них может почти ничего о нём не сказать. Более строгая проверка — восстановить вход с помощью остальных частиц и проверить результат в разных базисах.')
note(171,'Что мог бы сделать декодер с одной классической записью','Для шести равновероятных состояний кубита стратегия «измерить и приготовить заново» даёт точность до 2/3. Для 12 состояний трёхуровневой системы предел равен 1/2. При общей операции без подсказки о входе отбор части попыток не снимает этих границ.',88)
sec(292,'Ионы. Три способа получить сигнал успеха')
para(315,'В опыте Landsman и соавторов совместное измерение пары ионов сообщает, когда проверять оставшийся ион. Взвешиваем точность для каждого входа по частоте такого сигнала.',10,14)
rows=csvs('hayden_pairs')
label(367,'Пара');text(L+116,367,'Успех',8.7,'B',mid,'r')
text(B,367,'Точность среди успехов',8.7,'B',mid,'r')
def X(v):return L+162+(float(v)-.55)/.30*(A-180)
for k in [.55,.60,.65,.70,.75,.80,.85]:
 x=X(k);ln(x,383,x,488);text(x,505,str(round(k*100))+'%',8.3,'R',mid,'c')
ln(X(2/3),379,X(2/3),488,rust,1.1,[3,2])
for i,r in enumerate(rows):
 y=393+27*i;cl=teal if i<3 else mid
 text(L,y+3,['3 и 4','2 и 5','1 и 6','Контроль'][i],9.6,'B',cl)
 text(L+116,y+3,pct(r['P']),9.5,'R',nav,'r')
 span(X(r['box_min']),X(r['box_max']),y,cl);dot(X(r['F_success']),y,3.5,cl)
 xx=X(r['box_min'])-7 if i==3 else X(r['box_max'])+7
 rect(xx-30 if i==3 else xx-2,y-8,32,15,'#FFFFFF')
 text(xx,y+3,pct(r['F_success']),8.8,'B',cl,'r' if i==3 else 'l')
para(532,'Вертикальная линия обозначает 2/3. Отрезки показывают крайние результаты при сдвиге всех входных точек в пределах нарисованных погрешностей. У них нет заданного уровня доверия.',9.1,13,cl=mid)
sec(590,'Кутриты. Что делать, если частоты успеха неизвестны')
q=csvs('hayden_qutrit')
table(607,['Режим','Простое среднее','Диапазон при разных весах'],[(n,pct(r['F_mean']),pct(r['eigen_min'])+' – '+pct(r['eigen_max'])) for n,r in zip(['Смешивание','Тождественная операция'],q)],[9,304,A-10],23)
para(700,'Границы следуют из положительности общего оператора успеха при фиксированных высотах столбцов. Даже нижняя оценка 55,4% превышает 50%. В статье Blok и соавторов среднее 56,8%, по графику 56,6%. Для оценки использованы столбцы без подгонки.',9.8,14)
link(772,'Формулы, предпосылки и таблицы обеих работ',base.replace('tree','blob')+'/HAYDEN.md')
c.showPage()

top(2,'10     /     H2     •     16 КУБИТОВ','Может ли один сбой объяснить ошибки?')
para(111,'В архиве Quantinuum для каждой из 50 схем есть программа, ожидаемая строка и 20 результатов измерений. В идеале обратная половина схемы возвращает целевую строку. В 216 из 1 000 запусков хотя бы один бит оказался неверным.')
sec(181,'Модель одиночной ошибки в середине')
para(205,'Частота сбоя могла различаться между схемами. В случае сбоя выбрали один из 16 кубитов и одну из трёх осей Паули с одинаковыми вероятностями. Рассчитали 2 400 вариантов на полном векторе состояния. Для сравнения зафиксировали число неудач каждой схемы.')
tail=csvs('exact_tails')
def cumulative(field):
 return [(0,0)]+[(int(r['k']),float(r[field])) for r in tail]+[(16,216)]
panel(299,163,(0,16),(0,220),range(0,17,2),[0,54,108,162,216],
      ('Сколько раз ошиблись не более k битов','Порог k, неверных битов'),
      [('H2',teal,cumulative('observed'),True),('Модель',rust,cumulative('expected'),True)],0)
table(516,['Порог','Наблюдали','Ожидали','Разрыв'],[(r['k']+' или меньше',r['observed'],ru(r['expected']),ru(float(r['observed'])-float(r['expected']))) for r in tail[:4]],[9,242,373,A-9],21,1)
note(644,'Модель даёт слишком мало коротких ошибок','Даже при зависимости повторов внутри схемы для порога в четыре бита верхняя граница p равна 1,03 × 10⁻⁷ с поправкой на 15 порогов. Нужны независимость схем и сохранение условных средних. Другие положения и типы ошибок остаются возможны.',87)
para(752,'Сбой внесён только в расчёт. Данные прибора взяты из обычных зеркальных схем.',9.2,13,cl=mid)
link(778,'Точный расчёт, модель смеси и чувствительность к зависимым повторам',base.replace('tree','blob')+'/EXACT.md')
c.showPage()

top(3,'10     /     H2     •     16–56 КУБИТОВ','Что предсказывает ошибки на приборе?')
para(112,'Сравниваем схемы одинаковой ширины и глубины. В 19 группах по 50 схем одновременно учтены три признака. Ещё 50 схем использованы в парном сравнении. Вместе это 24 000 запусков. План основных тестов опубликован до проверки связи ошибок с углами.')
sec(184,'Изменение доли ошибок, процентные пункты')
para(208,'Каждый коэффициент даёт сдвиг на одно стандартное отклонение признака внутри группы. Для каждого исхода приведено p с поправкой по максимуму шести статистик.',9.9,14)
m=csvs('path_models')
table(247,['Признак','Строки','p','Биты','p'],[(n,signed(m[i]['beta']),ru(m[i]['max_p'],4),signed(m[i+3]['beta']),ru(m[i+3]['max_p'],4)) for i,n in enumerate(['Распространение','Смешивание осей','Стоимость свёртки'])],[9,241,306,423,A-9],23,0)
para(364,'Распространение измеряется средним числом позиций, затронутых ошибкой Паули. Связь с долей неверных битов даёт p = 0,01865 до поправки и 0,0956 после. Оценка стоимости относится к конкретному классическому алгоритму.',9.7,14)
sec(434,'Локальная зависимость от углов поворота')
para(459,'Для двух ошибочных битов считаем произведение квадратов синусов углов поворота. Сравниваем со средним по парам того же типа в той же схеме. У крайних пар величина равна квадрату concurrence сразу после их первого идеального взаимодействия.',9.9,14)
ctrl=csvs('path_controls')
table(517,['Тип пары','Ошибок','Сдвиг','После учёта суммы'],[(name,n,signed(ctrl[i]['observed'],4),signed(ctrl[i+2]['observed'],4)) for i,(name,n) in enumerate([('Связана в крайнем слое','667'),('Остальные пары','701')])],[9,274,366,A-9],24)
para(612,'Последний столбец показывает остаток после линейной поправки на сумму двух квадратов синусов. В обоих случаях он совместим с нулём. Сравнение с остальными парами и эта поправка дополнены после просмотра основного результата.',9.7,14)
note(669,'Что видно на одном ошибочном бите','В 1 989 таких запусках квадрат синуса угла ошибившегося кубита в среднем выше, чем у партнёра, на 0,0715. Примерная стандартная ошибка 0,0089. След углов виден даже там, где ошибся только один из двух кубитов.',85)
link(778,'План, 68,2 млн траекторий Паули, перестановочные тесты и модели шума',base.replace('tree','blob')+'/H2.md')
c.showPage()

top(4,'10     /     СОПОСТАВЛЕНИЕ ОПЫТОВ','Насколько вывод зависит от управления?')
para(112,'В двух других экспериментах можно сопоставить схемы при близких параметрах взаимодействия. Каждая установка даёт собственную измеряемую величину. Объединять их ошибки в одну численную оценку оснований нет.')
sec(178,'ЯМР протонов адамантана')
para(201,'При одном номинальном масштабе дипольной динамики сравниваем время, когда эхо падает до половины исходной величины. Варьируется число импульсов за цикл.',9.9,14)
series=csvs('many_signal_stats')
panel(277,115,(.19,.43),(.23,.31),[.20,.25,.30,.35,.40,.42],[.23,.25,.27,.29,.31],
      ('Время до полувысоты, мс','Коэффициент масштабирования взаимодействия'),
      [(name,cl,[(float(t['delta']),float(t[field])) for t in series],True) for name,cl,field in [('8 импульсов',rust,'t50_8P_ms'),('16 импульсов',teal,'t50_16P_ms')]],2)
para(448,'Точки рассчитаны линейной интерполяцией. При одном лишь монотонном спаде интервалы пересечения полувысоты разделяются только при коэффициенте 0,30. Для 8 импульсов это 0,238–0,277 мс, для 16 импульсов 0,288–0,320 мс.',9.7,14)
sec(521,'Корреляторы на сверхпроводящих кубитах')
para(546,'В двух сравнениях Mi и соавторов при том же числе операций iSWAP рост числа неклиффордовых вентилей сопровождался уменьшением среднеквадратичного отклонения от расчёта на 49% и 34%. Геометрия и глубина схем могли различаться.',9.7,14)
para(603,'На 100 схемах смена опорного сигнала для нормировки уменьшила число выходов за физические границы с 36 до 12. Такой выход оценки может возникнуть при делении на слабый опорный сигнал.',9.7,14)
note(667,'Что можно заключить о гипотезе «сетки»','Протоколы восстановления ограничивают модели полного перехода к классической записи. Минимальную стоимость декодирования опыты не определяют. Из этих данных нельзя установить дискретность вакуума или выбрать интерпретацию измерения.',86)
link(777,'Опыт ЯМР',base.replace('tree','blob')+'/MANY.md')
s='Корреляторы и нормировка';text(L+112,777,s,8.6,'R',teal);c.linkURL(base.replace('tree','blob')+'/OTOC.md',(L+112,H-780,L+250,H-767))
s='Материалы выпуска';text(B,777,s,8.6,'R',teal,'r');c.linkURL(base,(B-100,H-780,B,H-767))
c.showPage();c.save()
