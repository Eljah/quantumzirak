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
c=canvas.Canvas('reports/echo-grid.pdf',pagesize=A4)
c.setTitle('Есть ли шаг у квантовой вероятности? H2');c.setAuthor('Ретроспективный анализ • 16.12.2026')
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
 text(B,817,f'0{n}   /   02',8.5,'B',nav,'r')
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
 return list(csv.DictReader(open('echo-grid/'+('data' if raw else 'results')+'/'+name+'.csv')))
def ru(v,nd=2):
 return f'{float(v):,.{nd}f}'.replace(',',' ').replace('.',',')
base='https://github.com/Eljah/quantumzirak/tree/main/echo-grid'
source='https://github.com/Quantinuum/random-circuit-sampling/tree/b108bb9555ad01520f6543c10aee4e477f218fa4'
top(1,'05    /    QUANTINUUM H2','Есть ли шаг у квантовой вероятности?')
para(109,'Если близкие вероятности округляются до одного значения, у исходов внутри каждой ступени шансы уравниваются. На данных процессора H2 мы проверили, заметно ли это выравнивание. В основной выборке 10 000 измерений на 16, 24, 32 и 40 кубитах.',10.4,15.4)
sec(176,'Как увидеть округление, если каждый раз выпадает новая строка')
para(198,'Для каждой измеренной строки авторы эксперимента рассчитали её идеальную вероятность. Разделим её на среднюю вероятность по всем строкам. Полученное число x показывает, насколько вероятен исход. Так можно сравнивать результаты разных схем.',10,14.5)
# Normalized ideal probabilities and quantization rule, before renormalization.
X=L+36;Y=392;scaleX=(A-64)/3;scaleY=36
text(X,261,'Вес после округления, до нормировки',9,'B',mid)
for j in range(4):
 y=Y-j*scaleY;ln(X,y,X+scaleX*3,y);text(X-12,y+3,str(j),8.6,'R',mid,'r')
for j in range(7):
 x=X+j*.5*scaleX;ln(x,Y,x,Y+4,mid)
 text(x,Y+17,ru(j/2,1).removesuffix(',0'),8.6,'R',mid,'c')
 if j%2: ln(x,Y-3*scaleY,x,Y,mid,.55,[2,3])
ln(X,Y,X+scaleX*3,Y-3*scaleY,teal,1.7)
for j in range(4):
 x1=X+max(0,j-.5)*scaleX;x2=X+min(3,j+.5)*scaleX
 ln(x1,Y-j*scaleY,x2,Y-j*scaleY,rust,2.5)
 if j>0:ln(x1,Y-(j-1)*scaleY,x1,Y-j*scaleY,rust,1)
for x in [.7,1.3]:
 c.setFillColor(col(rust));c.circle(X+x*scaleX,H-Y+scaleY,3.6,stroke=0,fill=1)
text(B-7,Y+17,'x',9.5,'B',nav,'r')
ln(X,429,X+19,429,teal,1.8);text(X+26,432,'Без округления',9,'B',teal)
ln(X+176,429,X+195,429,rust,2);text(X+202,432,'Округление к ближайшему уровню',9,'B',rust)
para(457,'Иллюстрация для шага, равного средней вероятности. У исходов с x = 0,7 и x = 1,3 после округления одинаковый вес. Для теста ступеней исключаем всё, что округлилось бы в ноль.',9.4,13.5,cl=mid)
sec(510,'Что показали 7 000 запусков на 40 кубитах')
para(531,'Среди оставшихся исходов считаем попадания в нижние половины ненулевых ступеней. Если внутри ступени все строки равновероятны, долю определяет число самих строк в каждой половине. В расчёте использовано приближение Портера — Томаса и равномерный шум.',9.8,14)
direct=[v for v in csvs('steps') if v['n']=='40' and v['rule']=='nearest' and v['k'] in ['0','1','2']]
rows=[[h,ru(r['retained'],0),ru(r['lower'],0),ru(r['expected_lower'],1),p] for h,r,p in zip(['2⁻⁴⁰','2⁻⁴¹','2⁻⁴²'],direct,['0,00000011','0,029','1,000'])]
table(580,['Шаг','Осталось','В нижней части','При округлении','p с поправкой'],rows,[12,132,255,382,495],23,0)
rect(L,690,A,73,'#E3F3EF')
para(711,'Шаг 2⁻⁴⁰ плохо согласуется с данными. Для 2⁻⁴¹ результат чувствителен к выбору глубин. Значения p учитывают 160 сравнений. В отдельной проверке плавной модели ни один из 48 вариантов не дал убедительных свидетельств в пользу округления.',10,15,A-28,L+14,nav)
link(784,'Источник измерений   /   Quantinuum · random-circuit-sampling, ревизия b108bb9',source)
c.showPage()
top(2,'05    /    ГРАНИЦЫ ВЫВОДА','Что меняется, если шум возник раньше?')
para(109,'Предположим, что уже после всех ошибок у каждой схемы есть постоянное распределение. Его вероятности кратны шагу, а порядок совпадает с идеальным. Появление редкой строки тогда означает, что каждой более вероятной строке досталась хотя бы одна единица вероятности.',10.35,15.4)
sec(176,'Сколько попаданий должно быть у более вероятных строк')
para(198,'В каждой схеме отмечаем первый непустой диапазон малых вероятностей. Выше его верхней границы и до x = 0,5 считаем оставшиеся попадания. Для 40 кубитов подошли 337 из 350 схем. По ним осталось 6 269 запусков. Проверяем шаг, равный средней вероятности для каждого размера.',9.9,14.4)
d=[r for r in csvs('final_grid') if r['k']=='0']
rows=[[r['n'],ru(r['remaining'],0),ru(r['observed_below_half'],0),ru(r['min_expected'],1),typ] for r,typ in zip(d,['Полный расчёт','Полный расчёт','Приближение','Приближение'])]
table(262,['Кубиты','Осталось','Попадания','Минимум в среднем','Число строк'],rows,[12,125,226,379,495],23,3)
para(397,'Для 16 и 24 кубитов перебраны все строки 100 схем. Для 32 и 40 кубитов доли оценены по закону Портера — Томаса. Если ошибки меняют порядок вероятностей, эта проверка неприменима.',9.4,13.5,cl=mid)
rect(L,435,A,87,pale)
text(L+12,459,'1 496 попаданий при нижней границе ожидания 1 888',12,'B',nav)
para(480,'Для 40 кубитов результат сохраняется при исключении любой одной глубины. При шаге 2⁻⁴¹ нижняя граница падает до 944. Это уже согласуется с наблюдениями. Граница относится к среднему числу попаданий, отдельный опыт может дать меньше.',9.55,14,A-24,L+12)
sec(552,'Как сетка может остаться невидимой')
para(574,'Взяли четыре исхода с вероятностями 3%, 12%, 26% и 59%. Разбили единичный интервал в этих пропорциях и наложили четыре равноотстоящие точки. Каждая точка даёт своей области 25%. При новом независимом случайном сдвиге решётки перед каждым измерением средние вероятности точно возвращаются к исходным значениям.',10,14.5)
for j,label in enumerate(['3%','12%','26%','59%']):
 x0=L+A*[0,.03,.15,.41][j];width=A*[.03,.12,.26,.59][j]
 rect(x0,640,width-1,19,[rust,'#D78344',teal,nav][j])
 text(x0+width/2,631,label,8.4,'B',nav,'c')
for j in range(4):
 x0=L+(.08+.25*j)*A
 c.setFillColor(col('#FFFFFF'));c.circle(x0,H-649.5,3.4,stroke=0,fill=1)
para(678,'Один из сдвигов даёт веса 0%, 25%, 25% и 50%. В таблице примера проверены все 25 сдвигов с шагом 0,01. Такой алгоритм по одиночным исходам неотличим от исходного закона.',9.3,13.5,cl=mid)
para(724,'Эти тесты ограничивают определённые правила округления. Они не определяют устройство вакуума и не различают интерпретации с одинаковыми предсказаниями.',10.1,15,A,L,nav,'B')
link(765,'Методика, оценки мощности, измерения и код   /   Eljah/quantumzirak · echo-grid',base)
link(782,'Исходная статья   /   Physical Review X 15, 021052 (2025)','https://doi.org/10.1103/PhysRevX.15.021052')
c.showPage();c.save()
