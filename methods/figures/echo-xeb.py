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
c=canvas.Canvas('reports/echo-xeb.pdf',pagesize=A4)
c.setTitle('Исчезают ли малые амплитуды? Эксперимент H2');c.setAuthor('Ретроспективный анализ • 16.12.2026')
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
 return list(csv.DictReader(open('echo-xeb/'+('data' if raw else 'results')+'/'+name+'.csv')))
def ru(v,nd=2):
 return f'{float(v):,.{nd}f}'.replace(',',' ').replace('.',',')
base='https://github.com/Eljah/quantumzirak/tree/main/echo-xeb'
source='https://github.com/Quantinuum/random-circuit-sampling/tree/b108bb9555ad01520f6543c10aee4e477f218fa4'
top(1,'04    /    QUANTINUUM H2','Исчезают ли малые амплитуды?')
para(109,'Проверяем идею об ограниченной точности вычисления. Допустим, перед измерением все компоненты состояния с амплитудой ниже порога удаляются. Остальные вероятности перенормируются. Затем добавляется шум прибора. Возникнет ли дефицит редких исходов?',10.5,15.5)
rect(L,163,A,65)
for x,val,desc in [(L+13,'11 000','измерений в архиве'),(L+178,'550','случайных схем'),(L+337,'16, 24, 32, 40','кубитов в схемах')]:
 text(x,192,val,17,'B',teal);text(x,213,desc,9.3,'R',mid)
sec(260,'Что именно измерили')
para(282,'В каждом запуске процессор выдал строку битов. Авторы эксперимента рассчитали для неё идеальную вероятность p. Для сравнения разных размеров схем удобно разделить p на среднюю вероятность одной строки. Обозначим полученное отношение через x. При x < 0,5 вероятность исхода меньше половины средней по всем строкам.',10.1,15)
sec(365,'Как часто выпадали строки с x < 0,5')
para(386,'Из основной проверки исключена глубина 8. В оставшихся 10 000 запусках сравниваем число попаданий с прогнозом смеси идеального сигнала и равномерного шума без отсечения.',10.1,15)
direct=[r for r in csvs('no_cutoff') if r['t'] and float(r['t'])==.5]
rows=[[r['n'],ru(r['shots'],0),ru(r['observed'],0),ru(r['expected'],1),ru(r['se_residual'],1)] for r in direct]
table(420,['Кубиты','Запуски','Наблюдалось','Прогноз','Ошибка разности'],rows,[11,151,270,369,496],24,3)
para(560,'Вес сигнала оценён по тем же измерениям. Стандартная ошибка учитывает эту связь и группировку по геометрии схемы. Для 16 и 24 кубитов просчитаны все строки. Для 32 и 40 использовано приближение Портера — Томаса.',9.5,14,cl=mid)
rect(L,613,A,103,'#E3F3EF')
text(L+14,638,'В 37 проверках значимого дефицита не обнаружено',12,'B',teal)
para(659,'Проверены восемь относительных порогов на каждом из четырёх размеров и пять общих порогов амплитуды. Самое выраженное отклонение в сторону дефицита дали 24 кубита при x < 0,25. Получено 80 исходов при ожидаемых 92,1. Одностороннее p до поправки равно 0,098.',9.7,14,A-28,L+14)
para(739,'Можно поставить обратный вопрос. Если под порогом остался только шум, согласуется ли с ним распределение наблюдаемых исходов внутри этого диапазона?',10,15)
link(782,'Данные и схемы Quantinuum   /   random-circuit-sampling, ревизия b108bb9',source)
c.showPage()
top(2,'04    /    ГРАНИЦЫ ВЫВОДА','Мог ли под порогом остаться один шум?')
para(109,'На 40 кубитах из 7 000 запусков в диапазон x < 0,5 попали 2 003. Разделим этот диапазон пополам по вероятности. Если весь квантовый сигнал здесь удалён, ожидаемая доля в нижней части определяется только формой шума. Знать общую долю ошибок прибора не требуется.',10.3,15)
r=next(v for v in csvs('hard_cutoff') if v['n']=='40' and float(v['t'])==.5)
text(L,175,'Доля исходов с x < 0,25 среди всех исходов с x < 0,5',12,'B')
X=L+142;dx=(A-208)/60
for v in range(0,61,10):
 ln(X+dx*v,200,X+dx*v,268);text(X+dx*v,191,str(v)+'%',8.2,'R',mid,'c')
for j,(label,k,co) in enumerate([('Только шум',float(r['noise_ratio']),rust),('Эксперимент',float(r['observed_ratio']),teal)]):
 y=206+34*j
 text(L,y+13,label,9.9,'B',co);rect(X,y,dx*k*100,18,co)
 text(X+dx*k*100+6,y+13,ru(100*k)+'%',9.6,'B',co)
text(L,286,'Равномерный фон по строкам даёт больше исходов в нижней половине из-за распределения x.',9,'R',mid)
rect(L,303,A,94,pale)
text(L+12,326,'1 037 измерений против 1 126 ожидаемых при полном отсечении',11.5,'B',nav)
para(347,'При пороге модуля амплитуды 6,74 × 10⁻⁷ (округлённо) и выше наблюдения плохо согласуются с моделью. При равномерном фоне и приближении Портера — Томаса p = 0,00112 после поправки на 32 сравнения. Для порога 4,77 × 10⁻⁷ расхождение незначимо даже до поправки.',9.65,14,A-24,L+12)
sec(425,'Что изменится при другом шуме')
para(447,'Если фон даёт 55% исходов в нижней части вместо 56,22%, p с поправкой вырастает до 0,064. Эти 55% выбраны для оценки чувствительности. Независимой калибровки такого фона на 40 кубитах в расчёте нет.',10.1,15)
text(L,508,'Контроль по полным векторам для 16 и 24 кубитов',11.8,'B')
vs=csvs('readout')
rows=[]
for n in ['16','24']:
 a,b,d=[r for r in vs if r['n']==n]
 rows.append([n,a['below_half_t'],ru(a['expected_half_t']),ru(b['expected_half_t']),ru(d['expected_half_t'])])
table(522,['Кубиты','Наблюдалось','Равномерный фон','Один сбой бита','Минимум¹'],rows,[10,144,283,401,497],23)
para(610,'¹ Для каждой схемы выбрана наименьшая доля среди равномерного шума и ошибок каждого отдельного бита. Во всех вариантах отсечение фиксировано при x = 0,5. Граница зависит от модели ошибок. Переносить результат на произвольный шум нельзя.',9.4,13.5,cl=mid)
sec(680,'Что это говорит о гипотезе «сетки»')
para(701,'Расчёт проверяет одно правило обнуления амплитуд в заданном базисе. Он не определяет пространственный шаг вакуума или разрядность вычислений. Интерпретации квантовой механики, дающие одинаковые вероятности, здесь останутся неразличимыми.',10,14.5)
link(765,'Исходная статья   /   Physical Review X 15, 021052 (2025)','https://doi.org/10.1103/PhysRevX.15.021052')
link(782,'Подробная методика, таблицы и программа Java   /   Eljah/quantumzirak · echo-xeb',base)
c.showPage();c.save()
