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
c=canvas.Canvas('reports/echo-delay.pdf',pagesize=A4)
c.setTitle('Задержки в сети LIGO и Virgo');c.setAuthor('Ретроспективный анализ • 18.12.2026')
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
 text(L,817,'18 декабря 2026 г.     /     Задержки в сети LIGO и Virgo',8.3,'R',mid)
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
 return list(csv.DictReader(open('echo-delay/'+('data' if raw else 'results')+'/'+name+'.csv')))
def ru(v,nd=2):
 return f'{float(v):,.{nd}f}'.replace(',',' ').replace('.',',')
base='https://github.com/Eljah/quantumzirak/tree/main/echo-delay'

def note(y,t,s,h=83):
 rect(L,y,A,h,'#E3F2EE')
 text(L+13,y+21,t,11.6,'B',teal)
 end=para(y+39,s,9.8,14,A-25,L+13)
 assert end<y+h+9,(end,y+h)

from math import pi, sin, cos, sqrt, radians
base=base.replace('/tree/','/blob/')
def go(s):return base+'/'+s
def mark(x,y,r,cl):
 c.setFillColor(col(cl));c.circle(x,H-y,r,fill=1,stroke=0)
def choose(items,**kw):
 return next(r for r in items if all(r[k]==v for k,v in kw.items()))
def sign(x,d=3):
 return ('+' if x>0 else '−' if x<0 else '')+ru(abs(x),d)
def s1000(x):return sign(float(x)*1000,3)
def scaling(vals,factor):
 return [float(r)*factor for r in vals]
def desc(x,y,s):text(x,y,s,8.6,'R',mid)
def hdot(x,y,cl,s):
 mark(x,y-3,3,cl);text(x+8,y,s,8.8,'B',cl)
alt='#435C99'
scores=csvs('scores')
tests=csvs('transfer')
def result(case,frame,split):
 return choose(scores,case=case,frame=frame,split=split)
top(1,'28   /   ВРАЩЕНИЕ ЗЕМЛИ','Один прогноз для трёх приборов')
para(108,'Если общая модуляция шума приходит с постоянного небесного направления, при вращении Земли задержки между площадками меняются. Проверили, сохраняется ли 4 апреля связь, найденная по записям 1 и 3 апреля 2019 года.')
sec(183,'Выбранное направление не подтвердилось')
para(206,'Из 6144 вариантов взят максимум средней корреляции S. Фон поиска получен повторным выбором лучшего варианта при случайных сдвигах. На 4 апреля оставлен один фиксированный прогноз.',9.8,14,cl=mid)
def tx(v):return 299+225*v
for val in [-.5,0,.5,1]:
 x=tx(val);ln(x,275,x,382,nav if val==0 else line,.7)
 text(x,396,sign(val,1),8.3,'R',mid,'c')
for i,(r,t) in enumerate([(csvs('selection')[0],'Поиск'),(tests[0],'Проверка')]):
 y=303+55*i
 text(L,y-2,t,10.4,'B')
 text(L,y+13,'p = '+ru(r['p'],4),9,'R',mid)
 lo,md,hi,obs=[tx(float(r[k])*1000) for k in ['p025','p500','p975','score']]
 ln(lo,y,hi,y,'#93ACB7',4);ln(md,y-8,md,y+8,mid,1.5)
 mark(obs,y,4.4,teal);text(obs,y-13,s1000(r['score']),9,'B',teal,'c')
text(350,415,'Средняя корреляция × 1000',9,'B',mid,'c')
para(439,'Точка показывает измеренное значение. Отрезок охватывает центральные 95% результатов при сдвигах, штрих обозначает медиану. В поиске высокий пик обычен, поскольку на каждом повторе снова выбирается максимум.',9.1,13,cl=mid)
sec(503,'Что получилось за два часа проверки 4 апреля')
rows=[[caption]+[s1000(result('real',k,'test')[z]) for z in ('hl','hv','lv','score')] for k,caption in [('sky','Небесный прогноз'),('earth','Земной прогноз'),('zero','Без задержки')]]
table(518,['Модель','H1 и L1','H1 и V1','L1 и V1','S × 1000'],rows,[9,233,319,405,A-9],22,0)
para(625,'Все коэффициенты в таблице умножены на 1000. H1 и L1 — Хэнфорд и Ливингстон в США, V1 — Кашина в Италии. Земной прогноз фиксирует задержки относительно географии приборов.',9.25,13,cl=mid)
note(671,'Значение 0,5c не является измеренной скоростью','Из трёх проверенных скоростей 0,5c, c и 2c первая дала наибольшую корреляцию на начальных данных. Такой же или более высокий максимум получился в 1203 из 1999 случайных повторов.',80)
link(775,'Условия исходного поиска    /    PLAN.md',go('PLAN.md'))
c.showPage()

top(2,'28   /   ГЕОМЕТРИЯ','Как вращение меняет задержки')
para(109,'Для каждой точки сферы рассчитываем, когда один и тот же плоский фронт достиг бы каждого прибора. Разность времён задаёт сдвиг записей. Свет проходит самую длинную хорду между площадками за 27,29 мс. Для модели 0,5c предельное время вдвое больше.')
sec(184,'Карта поисковой части при 0,5c')
para(207,'Каждая точка — одно из 2048 направлений распространения. Кольцо выделяет максимум. По горизонтали отложено прямое восхождение, по вертикали — склонение.',9.4,13,cl=mid)
def color(m):
 from reportlab.lib.colors import Color
 x=min(1,abs(m)/.68)
 a,b=col('#EFF3F4'),col('#007269' if m>0 else '#B7552B')
 return Color(*(getattr(a,k)*(1-x)+getattr(b,k)*x for k in ('red','green','blue')))
def mpoint(ra,dec):
 t=radians(dec)
 return 292+208*(ra-180)/180*cos(t),348-89*sin(t)
for r in csvs('map'):
 if r['frame']!='sky' or r['beta']!='0.5':continue
 x,y=mpoint(float(r['az_deg']),float(r['dec_deg']))
 c.setFillColor(color(float(r['train_score'])*1000));c.circle(x,H-y,2.8,fill=1,stroke=0)
 if r['index']=='535':peak=x,y
for y,v in [(259,'+90°'),(348,'0°'),(437,'−90°')]:text(74,y+3,v,8,'R',mid,'r')
for x,v in [(84,'0°'),(292,'180°'),(500,'360°')]:text(x,456,v,8,'R',mid,'c')
c.setStrokeColor(col(nav));c.setLineWidth(1.4);c.circle(peak[0],H-peak[1],6,fill=0,stroke=1)
hdot(98,484,rust,'Отрицательная связь')
hdot(299,484,teal,'Положительная связь')
sec(523,'Какие задержки предсказывала выбранная точка')
pr=[r for r in csvs('prediction') if r['frame']=='sky']
rows=[]
for day in ['01','03','04']:
 subset=[r for r in pr if r['date'].endswith(day)]
 cells=[str(int(day))+' апреля']
 for k in ('hl_ms','hv_ms','lv_ms'):
  a=[float(r[k]) for r in subset];cells.append(sign(min(a),1)+' … '+sign(max(a),1))
 rows.append(cells)
table(540,['Дата UTC','H1 – L1, мс','H1 – V1, мс','L1 – V1, мс'],rows,[9,217,358,A-10],23,2)
para(653,'Плюс означает, что второй прибор должен был получить сигнал позже. В таблице приведены диапазоны по доступным интервалам, включая разрывы. Это модельные прогнозы.',9.1,13,cl=mid)
note(692,'На 4 апреля порядок прихода должен был измениться','Для Хэнфорда и Кашины прогноз сменился с положительного 1 апреля на отрицательный 4 апреля. При этих сдвигах согласованного роста мощности не обнаружено.',69)
link(782,'Проверка времён и координат    /    METHOD.md',go('METHOD.md'))
c.showPage()

top(3,'28   /   ДОПОЛНИТЕЛЬНЫЙ ТЕСТ','Повторился ли слабый сигнал?')
para(107,'При проверке разных фильтров 4 апреля выделился вариант с неизменными задержками в земной системе. Эту подсказку проверили на новых данных 5 и 6 апреля. До открытия следующих записей назначили последний повтор на 7 и 8 апреля.')
sec(181,'Прогноз не менялся на четырёх новых днях')
para(202,'Для пары Хэнфорд–Ливингстон выбрано −1,70 мс, для Хэнфорд–Кашина +20,71 мс, для Ливингстон–Кашина +22,41 мс. На всех трёх площадках исключены окрестности известных аппаратных частот.',9.5,14,cl=mid)
hdot(60,266,teal,'Хэнфорд и Ливингстон')
hdot(239,266,alt,'Хэнфорд и Кашина')
hdot(387,266,rust,'Ливингстон и Кашина')
extra=csvs('recheck')+csvs('repeat')
def newday(d):return choose(extra,frame='earth',mask='wide',split='2019-04-0'+str(d))
def ybar(x):return 422-86*x
for v in [-.5,0,.5,1,1.5]:
 ln(88,ybar(v),B,ybar(v),nav if v==0 else line,.8)
 text(80,ybar(v)+3,sign(v,1),8.4,'R',mid,'r')
for i in range(4):
 row=newday(i+5)
 x=147+i*114
 for j,k in enumerate(('hl','hv','lv')):
  v=float(row[k])*1000
  rect(x+(j-1)*22-9,min(ybar(v),422),18,max(.4,abs(86*v)),[teal,alt,rust][j])
 text(x,481,str(i+5)+' апреля',8.5,'B',mid,'c')
desc(L,501,'Для удобства все коэффициенты корреляции на рисунке и в таблице умножены на 1000.')
rr=[]
for key,f,label in [('fresh','recheck','5–6 апреля'),('repeat','repeat','7–8 апреля')]:
 r=choose(extra,frame='earth',mask='wide',split=key)
 rr.append([label]+[s1000(r[k]) for k in ('hl','hv','lv','score')]+[ru(csvs(f+'_test')[0]['p'],4)])
table(521,['Дата UTC','H1 и L1','H1 и V1','L1 и V1','Среднее','p'],rr,[9,161,245,331,415,A-8],24,1)
para(619,'У двух станций LIGO коэффициент почти одинаков в обеих выборках. У пары Хэнфорд–Кашина он меняет знак. Критерий был задан для среднего трёх пар. Для проверки одной пары потребуются другие данные.',9.7,14,cl=mid)
note(680,'Первый тест прошёл порог 0,05, итоговый повтор не прошёл','В финальной выборке при случайных сдвигах 1529 из 19 999 результатов оказались не ниже наблюдаемого. Сохранение положительного знака заслуживает внимания, но устойчивость связи не установлена.',82)
link(783,'Задержки и правило остановки    /    REPEAT_PLAN.md',go('REPEAT_PLAN.md'))
c.showPage()

top(4,'28   /   КОНТРОЛЬ','Распознаёт ли метод движение фронта?')
para(107,'К реальным рядам добавили общую модуляцию мощности с известными задержками. Один искусственный сигнал менял проекции при вращении Земли, другой сохранял постоянные задержки. Во всех опытах максимум выбрали на 1 и 3 апреля, затем открыли 4 апреля.')
sec(183,'Какая модель лучше переносится на 4 апреля')
desc(L,207,'Средняя корреляция × 1000. Чем длиннее столбец, тем сильнее совпадение в новом интервале.')
hdot(61,236,teal,'Небесная модель')
hdot(225,236,alt,'Земная модель')
hdot(389,236,'#808F9C','Без задержки')
for v in [0,5,10,15,20]:
 x=195+v*14
 ln(x,260,x,465,mid if v==0 else line,.6)
 text(x,478,ru(v,0),8.5,'R',mid,'c')
for i,(key,name,sub) in enumerate([('sky15','Небесная добавка','амплитуда 0,15'),('earth15','Земная добавка','амплитуда 0,15'),('sky05','Небесная добавка','амплитуда 0,05')]):
 y=267+i*72
 text(L,y+21,name,10.2,'B');desc(L,y+36,sub)
 for j,(fr,clr) in enumerate(zip(('sky','earth','zero'),(teal,alt,'#808F9C'))):
  v=float(result(key,fr,'test')['score'])*1000
  rect(195,y+j*17,14*v,12,clr);text(200+14*v,y+j*17+10,ru(v,2),8.7,'B',clr)
sec(522,'Заданные 120° и +30° восстановлены с ошибкой 0,89°')
para(547,'Для обеих небесных добавок поиск выбрал скорость c и точку 118,99°, +29,84°. При неподвижной добавке на 4 апреля сильнее оказалась модель с постоянными задержками. Геометрия трёх площадок допускает разные пространственные направления с близкими задержками.')
para(616,'Амплитуды приведены в единицах логарифма мощности. Мы умножали мощность каждой площадки на экспоненту общего случайного ряда с задержкой, сглаженного на 1,5 мс. Это программная проверка после регистрации.',9.8,14,cl=mid)
note(685,'Граница физического вывода','Наблюдение проверяет конкретную модель модуляции шума. Этот опыт не устанавливает устройство вакуума и не позволяет различить интерпретации квантовой механики с одинаковой статистикой.',80)
link(786,'Как повторить расчёт и независимые проверки    /    REPRODUCE.md',go('REPRODUCE.md'))
c.showPage()
c.save()
