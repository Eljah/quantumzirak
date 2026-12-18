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
c=canvas.Canvas('reports/echo-common.pdf',pagesize=A4)
c.setTitle('Общий шум в разных приборах');c.setAuthor('Ретроспективный анализ • 18.12.2026')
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
 text(L,817,'18 декабря 2026 г.     /     Общий шум в разных приборах',8.3,'R',mid)
 text(B,817,f'0{n}   /   03',8.5,'B',nav,'r')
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
 return list(csv.DictReader(open('echo-common/'+('data' if raw else 'results')+'/'+name+'.csv')))
def ru(v,nd=2):
 return f'{float(v):,.{nd}f}'.replace(',',' ').replace('.',',')
base='https://github.com/Eljah/quantumzirak/tree/main/echo-common'

def note(y,t,s,h=83):
 rect(L,y,A,h,'#E3F2EE')
 text(L+13,y+21,t,11.6,'B',teal)
 end=para(y+39,s,9.8,14,A-25,L+13)
 assert end<y+h+9,(end,y+h)

base=base.replace('/tree/','/blob/')
def go(t):
 return base+'/'+t
def dot(x,y,color,r=3):
 c.setFillColor(col(color));c.circle(x,H-y,r,fill=1,stroke=0)
def sign(v,n=4):
 return ('+' if v>0 else '−' if v<0 else '')+ru(abs(v),n)
def circlezero(x,y): dot(x,y,nav,2)
def choose(items,**kw):
 return next(r for r in items if all(r[k]==v for k,v in kw.items()))

qr=csvs('qr_rounds')
net=csvs('network')
q=[r for r in qr if r['inject']=='0' and r['n']=='256']
qm=[r for r in q if r['round'].isdigit()]
g=[r for r in net if r['inject']=='0' and r['band']=='1024']
assert len(qm)==24 and len(g)==10
top(1,'27    /    CURBy-Q','Если связь меняет знак')
para(108,'Иногда два прибора могут чаще совпадать, а в другие моменты чаще расходиться. В среднем получится около 50% совпадений. Мы проверили, становятся ли такие участки заметнее, когда сравниваются одни и те же испытания.')
sec(188,'359 989 248 пар настроек двух оптических генераторов')
para(211,'Каждая точка показывает один раунд. В окнах по 256 пар мы умножили квадрат корреляции на 255. По вертикали показана разность между средним этого показателя при точном совпадении времени и при сдвигах.',9.6,14,cl=mid)
def Y(v):return 352-v*4950
def X(i):return 101+i*17.8+19*(i>=12)
for v in [-.015,-.01,-.005,0,.005,.01,.015]:
 y=Y(v);ln(89,y,B,y,nav if v==0 else line,.9 if v==0 else .55)
 text(80,y+3,sign(v,3),8.4,'R',mid,'r')
for i,r in enumerate(qm):
 x=X(i);y=Y(float(r['delta']));cl=teal if i<12 else '#5369A0'
 ln(x,Y(0),x,y,cl,1.5);dot(x,y,cl,3.4)
ln((X(11)+X(12))/2,267,(X(11)+X(12))/2,438,mid,.55,[2,3])
for i,label,color in [(0,'Октябрь 2023',teal),(12,'Август 2025','#5369A0')]:
 text((X(i)+X(i+11))/2,455,label,9.1,'B',color,'c')
sec(493,'Оба периода дали результат вблизи нуля')
rows=[]
for k,label in [('early','Первая серия'),('late','Вторая серия'),('all','Вместе')]:
 r=choose(q,round=k)
 rows.append([label,ru(r['matched_q'],6),ru(r['all_q'],6),sign(float(r['delta']),6),ru(r['sd'],6)])
table(510,['Раунды','Одновременно','Со сдвигами¹','Разность','Разброс'],rows,[9,209,311,413,A-10],23,2)
para(621,'¹ В среднее входит нулевой сдвиг. Разброс соответствует одному стандартному отклонению при случайном сдвиге. Проверялись настройки измерения, исходы фотонов в расчёт не входили.',9.1,13,cl=mid)
note(662,'Признаков кратковременной связи нет, p = 0,641','При искусственной подмене 1% битов с переменным знаком совпадения по-прежнему составили около 50%. При этом выбранный тест уверенно обнаружил добавку. У одной станции дополнительное смешивание битов ограничивает вывод о первичных источниках.',87)
link(776,'Окна, формула и отбор раундов    /    CHOICES.md',go('CHOICES.md'))
c.showPage()

top(2,'27    /    LIGO И VIRGO','Когда усиливается шум')
para(108,'За 5 часов 20 минут 32 секунды общей записи мы сравнили, как менялась мощность шума в трёх обсерваториях. Взяли окна по 125 мс и частоты от 1024 до 1408 Гц, без верхней границы. Время сверили по GPS.')
sec(189,'Средняя корреляция по трём парам приборов')
text(L,211,'Черта показывает центральные 95% результатов со случайными сдвигами. Точка показывает измерение.',9.1,'R',mid)
def axis(v):return 364+48000*v
for v in [-.003,-.002,-.001,0,.001,.002,.003]:
 x=axis(v);ln(x,232,x,365,nav if v==0 else line,.7)
 text(x,382,sign(v,3),8,'R',mid,'c')
for i,(band,title) in enumerate([('1024','Основная полоса'),('masked','Без двух линий'),('256','256–640 Гц')]):
 y=254+i*45
 row=choose(net,inject='0',scope='all',band=band)
 quant=csvs('network_'+band+'_0_quantiles')
 lo,hi=[axis(float(choose(quant,fraction=t)['quantile'])) for t in ['0.025','0.975']]
 label=float(row['mean'])
 text(L,y-1,title,9.6,'B')
 text(L,y+13,sign(label,6),9,'R',mid)
 ln(lo,y,hi,y,'#73939C',2.4)
 for x in (lo,hi):ln(x,y-5,x,y+5,'#73939C',1.4)
 dot(axis(label),y,teal if i==0 else nav,5)
sec(426,'Как менялся результат по дням')
rr=[]
for r in g:
 if r['scope'].startswith('2019') or r['scope']=='all':
  label='Все дни' if r['scope']=='all' else str(int(r['scope'][-2:]))+' апреля 2019'
  rr.append([label,r['blocks']]+[sign(float(r[k]),5) for k in ['hl','hv','lv','mean']])
table(443,['Дата UTC','Блоки','H1 и L1','H1 и V1','L1 и V1','Среднее'],rr,[9,166,244,325,411,A-10],22,3,9.4)
para(577,'H1 и L1 — обсерватории LIGO в Хэнфорде и Ливингстоне, V1 — Virgo в Кашине. Каждый блок длится 32 секунды. В сводной строке каждый из 601 блока имеет одинаковый вес.',9.6,14,cl=mid)
note(636,'Общего роста мощности не обнаружено, p = 0,703','В данных LIGO присутствуют искусственные сигналы, имитирующие пульсары. После исключения окрестностей 1220 и 1391 Гц средняя корреляция поменяла знак и осталась в пределах обычного разброса. Это дополнительная проверка.',92)
link(756,'Описание измерений и отбора    /    NETWORK.md',go('NETWORK.md'))
link(776,'Все интервалы и сочетания приборов    /    network.csv',go('results/network.csv'))
c.showPage()

top(3,'27    /    ЧУВСТВИТЕЛЬНОСТЬ','Какой эффект мог остаться незаметным')
para(108,'Мы сдвинули реальные ряды обсерваторий друг относительно друга, затем в каждое окно длительностью 125 мс добавили общую модуляцию. Она усиливала или ослабляла мощность сразу на трёх площадках. Знак выбирался случайно для каждого окна.')
sec(188,'Сколько раз тест обнаружил добавку')
para(211,'Для каждой амплитуды использовали 200 наборов сдвигов и знаков. Сравнивали с одним и тем же порогом, полученным на исходных записях.',9.6,14,cl=mid)
sensitivity=[r for r in csvs('sensitivity') if r['model']=='HLV_replay']
for i in (0,50,100,150,200):
 y=426-i*.88
 ln(88,y,B,y,line)
 text(78,y+3,str(i),8.7,'R',mid,'r')
for i,r in enumerate(sensitivity):
 x=126+71*i;h=.88*int(r['hits'])
 rect(x-17,426-h,34,h,teal if i>=2 else '#7896A2')
 text(x,418-h,r['hits'],9.5,'B',nav,'c')
 text(x,444,ru(r['amplitude'],3),9,'R',mid,'c')
text((88+B)/2,465,'Амплитуда добавки к натуральному логарифму мощности',9.2,'B',mid,'c')
sec(510,'При модуляции около 1% тест пропустил 162 сигнала из 200')
para(535,'Модуляцию около 2% обнаружили в 200 случаях из 200. Эта оценка относится к выбранной форме сигнала и конкретным данным. Она не гарантирует обнаружение произвольного физического воздействия той же амплитуды.')
para(600,'У двух генераторов CURBy-Q тест реагирует на связь длительностью около миллисекунды. Интерферометры проверяют другой масштаб времени. Ни один из архивов не позволяет заново измерить частоту около 9 МГц из предыдущего выпуска.')
note(665,'Что можно заключить о гипотезе общего такта','Два ожидаемых признака синхронности не найдены. На вывод влияют обработка, выбор длительности окон и общий источник запуска в CURBy. Расчёты не определяют устройство вакуума и не различают интерпретации с одинаковыми предсказаниями.',87)
link(772,'Чувствительность и допущения    /    SENSITIVITY.md',go('SENSITIVITY.md'))
link(788,'Независимый повтор по исходным данным    /    REPRODUCE.md',go('REPRODUCE.md'))
c.showPage()
c.save()
