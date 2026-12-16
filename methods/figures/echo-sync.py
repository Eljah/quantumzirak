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
c=canvas.Canvas('reports/echo-sync.pdf',pagesize=A4)
c.setTitle('Связаны ли удалённые генераторы?');c.setAuthor('Ретроспективный анализ • 16.12.2026')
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
 return list(csv.DictReader(open('echo-sync/'+('data' if raw else 'results')+'/'+name+'.csv')))
def ru(v,nd=2):
 return f'{float(v):,.{nd}f}'.replace(',',' ').replace('.',',')
base='https://github.com/Eljah/quantumzirak/tree/main/echo-sync'

def forest(y,rows,lo,hi,step,bar=24):
 x0=L+134;w=273
 def X(v):return x0+w*(v-lo)/(hi-lo)
 for i in range(int(lo),int(hi)+1,step):
  v=X(i);ln(v,y-12,v,y+bar*(len(rows)-1)+11,mid if i==0 else line,.85 if i==0 else .45)
  text(v,y+bar*(len(rows)-1)+26,str(i).replace('-','−'),8,'R',mid,'c')
 for j,(t,v,a,b,cl) in enumerate(rows):
  z=y+bar*j
  text(L,z+3,t,9.5,'B' if cl!=mid else 'R',cl)
  ln(X(a),z,X(b),z,cl,1.5)
  for n in [a,b]:ln(X(n),z-3,X(n),z+3,cl,1.05)
  c.setFillColor(col(cl));c.circle(X(v),H-z,3,stroke=0,fill=1)
  text(B-8,z+3,('+' if v>0 else '')+ru(v,1).replace('-','−'),9.5,'B',cl,'r')
def note(y,t,s,h=83):
 rect(L,y,A,h,'#E3F2EE')
 text(L+13,y+21,t,11.6,'B',teal)
 end=para(y+39,s,9.8,14,A-25,L+13)
 assert end<y+h+9,(end,y+h)
def point(r,q,keys,cl=mid,f=1):return (q,*[float(r[k])*f for k in keys],cl)

top(1,'07     /     СЕТЬ GCP','Связаны ли удалённые генераторы?')
para(108,'Проверили, отклоняются ли показания приборов на разных континентах одновременно в одну сторону. В двух суточных записях международной сети GCP совмещение по часам не дало убедительного преимущества перед случайным сдвигом времени.')
sec(177,'1 июня 2010 года   /   расстояния между группами от 5 011 км')
rect(L,192,A,62)
for x,v,t in [(L+13,'25 и 29','станций в двух группах'),(L+184,'86 400','секунд наблюдения'),(L+341,'99 999','случайных сдвигов')]:
 text(x,217,v,16,'B',teal);text(x,237,t,9,'R',mid)
para(277,'Каждую секунду станция сохраняла число единиц в выборке из 200 бит. Внутри 15-минутных окон учитывали среднее и разброс каждого прибора. Взяли только полные окна. Если между станциями есть общая причина отклонений, ожидаем корреляцию при нулевом сдвиге.',10,14.8)
text(L,342,'Средняя корреляция между группами, в миллионных долях',11,'B')
text(L,360,'Усы показывают приближённые 95%-е интервалы для отдельных оценок по 96 окнам.',9,'R',mid)
g=csvs('network')
labels=['Число единиц','Сила колебаний','Связь соседних секунд']
forest(390,[point(g[k],labels[k],['r','lo95','hi95'],teal,1e6) for k in range(3)],-500,500,250,32)
para(511,'Первая оценка равна +0,000125. При случайном сдвиге второй группы в 33,5% случаев получилась связь не слабее по абсолютной величине. Сила колебаний и связь соседних секунд тоже не менялись согласованно на статистически значимом уровне.',10.2,15)
sec(584,'Проверка на другой дате')
para(605,'1 января 2024 года осталось по три станции в каждой группе. Из-за меньшего числа приборов неопределённость выше. Для связи соседних секунд получили p = 0,082 до поправки и 0,490 после учёта всех шести проверок на двух датах.',10,14.7)
note(664,'Что здесь можно ограничить','Если все приборы одинаково реагируют на один общий сигнал, верхний край интервала первой оценки соответствует примерно 0,038% вариации показаний в этот день. Сеть сохраняет обработанные суммы. Точная одновременность отдельных битов неизвестна.',87)
link(774,'Архив GCP и правила отбора   /   методика, ссылки на первоисточники и таблицы',base+'/NETWORK.md')
c.showPage()

top(2,'07     /     ETH ZÜRICH','Сколько битов могли быть общими?')
para(109,'В эксперименте ETH Zürich 2026 года два оптических генератора на расстоянии около 30 м выбирали настройки измерения. Сравнили 1 342 177 280 пар этих решений. Исходы измерений запутанных кубитов использовали отдельно для проверки чтения файлов.')
sec(179,'В файлах обнаружились служебные биты')
para(201,'Преобразование из архива захватывает заголовок NumPy длиной 128 байт. В каждой из 20 серий получается 512 искусственных несовпадений. Мы воспроизвели оба архивных вектора побитово, затем пропустили заголовки и вернули последние 512 испытаний каждой серии.',10,15)
table(262,['Чтение файлов','Совпадения','Изменение','CHSH'],[
 ['С заголовком','671 106 427','0','2,270752'],
 ['Только испытания','671 111 573','+5 146','2,270799']],[10,267,378,498],24,1)
para(357,'Оба значения CHSH округляются до 2,271. Сравнение относится к файлам архива. Оно не устанавливает, какие версии файлов были использованы на каждом этапе подготовки статьи.',9.8,14.6)
sec(417,'Избыток совпадений на миллион пар')
text(L,438,'Ноль соответствует локальному ожиданию. Интервалы учитывают все 92 сопоставления ETH и NIST.',9,'R',mid)
paired=csvs('paired')
r=[v for v in paired if v['source']=='ETH' and v['lag']=='0']
forest(471,[point(v,t,['excess_per_million','lo95_x92_ppm','hi95_x92_ppm'],teal) for v,t in zip(r,['Сами биты','Признак смены бита'])],-80,80,40,34)
para(562,'Для проверки чувствительности на копии записи подменили один бит из каждых 1 024 соответствующим битом другого прибора. На миллион позиций внесли 976,56 копии. Расчёт восстановил 976,00.',10.2,15)
note(629,'Предел простой модели   /   около 129 копий на миллион','Таков верхний край интервала для доли копий, если без копирования биты независимы и равновероятны. Каждый генератор объединяет восемь оптических источников операцией XOR. Поэтому наблюдение ограничивает только эффект, сохранившийся на выходе.',88)
link(752,'Kulikov и соавторы   /   статья в Nature, 2026','https://doi.org/10.1038/s41586-026-10521-8')
link(771,'Аудит формата и ссылки на архив ETH Zürich',base+'/ETH.md')
c.showPage()

top(3,'07     /     NIST','Сохранился ли избыток совпадений?')
para(108,'В первой серии эксперимента NIST нашли около 100 лишних совпадений настроек на миллион пар. До поправки на число проверок p = 0,037. После поправки результат статистически незначим. Для шести других серий заранее выбрали одну проверку при нулевой задержке.')
sec(176,'Отклонение от ожидания на миллион пар')
text(L,197,'Показаны отдельные 95%-е интервалы без поправки на перебор. Время в подписях взято из имён файлов.',9,'R',mid)
follow=csvs('follow')
rows=[point(next(v for v in paired if v['source']=='NIST' and v['lag']=='0' and v['metric']=='bit'),'03_43   /   первая',['excess_per_million','lo95_ppm','hi95_ppm'],rust)]
for j,v in enumerate(follow[:7]):rows.append(point(v,'Шесть серий вместе' if j==6 else v['sample'],['excess_per_million','lo95_ppm','hi95_ppm'],teal if j==6 else mid))
forest(226,rows,-200,200,100,24)
rect(L,445,A,62)
for x,v,t in [(L+13,'968 650 752','пары в шести сериях'),(L+196,'−14,94','на миллион пар'),(L+361,'0,337','двустороннее p')]:
 text(x,470,v,16,'B',teal);text(x,490,t,9,'R',mid)
para(530,'Первоначальный избыток не воспроизвёлся. Погрешность оценивали по временным группам. После исключения всей серии 19_45, в которой было особенно много отметок сбоя синхронизации, оценка почти не изменилась и составила −14,85 на миллион.',10,14.7)
sec(592,'Независимые эксперименты в Вене и Мюнхене')
para(614,'По опубликованным таблицам Вены проверили 17,34 млрд настроек, Мюнхена — 55 568 принятых испытаний. Значимой связи между сторонами в пределах одного испытания не выявлено. Для поиска задержанных эффектов нужен порядок событий.',10,14.6)
note(670,'Граница вывода','Данные ограничивают конкретные виды связи на выходах приборов. Для проверки общего вычислительного ресурса нужно независимо менять нагрузку в одной лаборатории и одновременно наблюдать другую.',83)
link(775,'Данные NIST   /   отбор, формулы и перепроверка',base+'/FAST.md')
text(B,775,'QuantumZirak   /   выпуск 7',8.6,'B',mid,'r')
c.showPage();c.save()
