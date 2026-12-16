package sky;

import java.io.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import java.nio.file.*;
import static java.lang.Math.*;

/** Daily fixed effects, joint harmonics and month-level estimates of projected clock-link shifts. */
public final class Links {
    static final double Y=365.2422;
    static final double[] F={1,1+1/Y,1-1/Y,2,2+1/Y,2-1/Y,2+2/Y,2-2/Y,28.9841042/15,13.9430356/15};
    static final String[] NAMES={"S1","K1","P1","S2","S2plus","S2minus","K2","S2minus2","M2","O1"};
    static final String[] CH={"delta","tw","ppp"};
    static final int D=F.length*2, P=D+CH.length;
    record Row(int issue,int time,int tw,int ppp,int diff){}
    record Month(int id,double[][] sums,int points,int days){}
    record Series(List<Month> months,int points,int days){}
    static final class Day {
        final List<Row> obs=new ArrayList<>();
        // Project every column off the same intercept and time slope before accumulating X'X and X'y.
        void addTo(double[][] gram){
            double[][] z=new double[obs.size()][P];
            double[] tx=new double[obs.size()],m=new double[P],b=new double[P];
            double center=obs.stream().mapToDouble(Row::time).average().orElseThrow(),ss=0;
            for(int i=0;i<obs.size();i++){
                Row r=obs.get(i);double u=(r.time-center)*1e-4;tx[i]=u;ss+=u*u;
                double t=r.time*1e-4-51544.5;
                for(int k=0;k<F.length;k++){
                    double a=2*PI*(t*F[k]);z[i][2*k]=cos(a);z[i][2*k+1]=sin(a);
                }
                z[i][D]=r.diff;z[i][D+1]=r.tw;z[i][D+2]=r.ppp;
                for(int j=0;j<P;j++){m[j]+=z[i][j];b[j]+=z[i][j]*u;}
            }
            for(int i=0;i<obs.size();i++){
                double[] h=z[i];
                for(int j=0;j<P;j++)h[j]-=m[j]/obs.size()+tx[i]*b[j]/ss;
                for(int j=0;j<D;j++)for(int k=0;k<P;k++)gram[j][k]+=h[j]*h[k];
            }
        }
    }
    static class Stats {
        double[][] sums=new double[D][P];
        int points,days;
        void add(Day d){d.addTo(sums);points+=d.obs.size();days++;}
    }
    static double[][] inverse(double[][] gram){
        double[][] matrix=new double[D][2*D];
        for(int r=0;r<D;r++){System.arraycopy(gram[r],0,matrix[r],0,D);matrix[r][r+D]=1;}
        for(int k=0;k<D;k++){
            int best=k;
            for(int i=k+1;i<D;i++)if(abs(matrix[i][k])>abs(matrix[best][k]))best=i;
            double[] tmp=matrix[k];matrix[k]=matrix[best];matrix[best]=tmp;
            double d=matrix[k][k];if(abs(d)<1e-10)throw new IllegalStateException("Singular design");
            for(int j=0;j<2*D;j++)matrix[k][j]/=d;
            for(int i=0;i<D;i++)if(i!=k){
                double f=matrix[i][k];for(int j=0;j<2*D;j++)matrix[i][j]-=f*matrix[k][j];
            }
        }
        double[][] inv=new double[D][D];
        for(int k=0;k<D;k++)System.arraycopy(matrix[k],D,inv[k],0,D);
        return inv;
    }
    // For t with v degrees of freedom, density of atan(t/sqrt(v)) is proportional to cos(angle)^(v-1).
    static double integral(int k,double b){
        double i0=b,i1=sin(b);if(k==0)return i0;
        for(int j=2;j<=k;j++){double i2=(sin(b)*pow(cos(b),j-1)+(j-1)*i0)/j;i0=i1;i1=i2;}
        return i1;
    }
    static double critical(int n){
        int v=n-1;double lo=0,hi=PI/2,q=(1-2*.05/3)*integral(v-1,hi);
        for(int i=0;i<60;i++){double a=(lo+hi)/2;if(integral(v-1,a)<q)lo=a;else hi=a;}
        return sqrt(v)*tan((lo+hi)/2);
    }
    static final class Fit {
        final Series data; final double[][] gram=new double[D][P],b=new double[3][D],inv;
        Fit(Series s){
            data=s;
            for(Month m:s.months)for(int i=0;i<D;i++)for(int j=0;j<P;j++)gram[i][j]+=m.sums[i][j];
            inv=inverse(gram);
            for(int i=0;i<D;i++)for(int j=0;j<D;j++)for(int a=0;a<3;a++)b[a][i]+=inv[i][j]*gram[j][D+a];
        }
        int size(){return data.months.size();}
        double amp(int ch,int i){return hypot(b[ch][i],b[ch][i+1]);}
        // Sandwich computed in a single direction. Cluster score = w'(X'X)^-1 X_g' e_g.
        double se(int ch,int i,double c,double s,int block){
            Map<Integer,Double> score=new TreeMap<>();
            for(Month m:data.months){
                double z=0;
                for(int j=0;j<D;j++){
                    double e=m.sums[j][D+ch];
                    for(int k=0;k<D;k++)e-=m.sums[j][k]*b[ch][k];
                    z+=(inv[i][j]*c+inv[i+1][j]*s)*e;
                }
                int ix=(m.id/100)*12+(m.id%100-1);score.merge(ix/block,z,Double::sum);
            }
            double ss=0;for(double u:score.values())ss+=u*u;
            return sqrt(ss*score.size()/(score.size()-1));
        }
        void report(PrintWriter out,String route,String span){
            for(int a=0;a<3;a++)for(int k=0;k<F.length;k++){
                int i=k*2;
                out.printf("%s,%s,%s,%s,%.12f,%d,%d,%d,%.10f,%.10f,%.10f,%.10f,%.10f%n",route,span,CH[a],NAMES[k],F[k],
                    size(),data.days,data.points,b[a][i],b[a][i+1],amp(a,i),se(a,i,1,0,1),se(a,i,0,1,1));
            }
        }
    }
    static Series slice(Map<Integer,Stats> data,int lo,int hi){
        List<Month> v=new ArrayList<>();int n=0,d=0;
        for(var item:data.entrySet())if(item.getKey()>=lo&&item.getKey()<=hi){
            Stats s=item.getValue();n+=s.points;d+=s.days;v.add(new Month(item.getKey(),s.sums,s.points,s.days));
        }
        return new Series(v,n,d);
    }
    static PrintWriter out(String key,String headers)throws IOException{
        var o=new PrintWriter(Files.newBufferedWriter(Path.of("results/link_"+key+".csv")));o.println(headers);return o;
    }
    static void check(PrintWriter test,PrintWriter more,PrintWriter shift,String name,Fit train,Fit hold){
        for(int ch=0;ch<3;ch++)for(int i:new int[]{2,4,0,12}){
            double a=train.amp(ch,i),b=hold.amp(ch,i);
            double c=train.b[ch][i]/a,s=train.b[ch][i+1]/a;
            double proj=c*hold.b[ch][i]+s*hold.b[ch][i+1];
            double e=hold.se(ch,i,c,s,1),crit=critical(hold.size()),lower=proj-crit*e;
            double quad=c*hold.b[ch][i+1]-s*hold.b[ch][i];
            if(i==2)test.printf("%s,%s,%d,%d,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%s%n",
                name,CH[ch],train.size(),hold.size(),train.b[ch][i],train.b[ch][i+1],hold.b[ch][i],hold.b[ch][i+1],
                a,b,proj,e,crit,lower,train.size()>=24&&hold.size()>=24&&lower>0);
            more.printf("%s,%s,%s,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f%n",name,CH[ch],NAMES[i/2],
                a,b,proj,quad,toDegrees(atan2(quad,proj)),e,hold.se(ch,i,c,s,3),hold.se(ch,i,c,s,6));
            if(i==2&&ch==0)for(int m=0;m<3;m++)
                shift.printf("%s,%s,%.10f,%.10f,%.10f%n",name,CH[m],c*hold.b[m][i]+s*hold.b[m][i+1],
                  c*hold.b[m][i+1]-s*hold.b[m][i],hold.se(m,i,c,s,1));
        }
    }
    public static void run()throws IOException{
        analyze(false);
        analyze(true);
    }
    static void analyze(boolean other)throws IOException{
        String prefix=other?"other_":"";
        Set<String> replaced=new HashSet<>();
        String[] files=other?new String[]{"link_other_data","link_data"}:new String[]{"link_data"};
        var inputs=new TreeMap<String,TreeMap<Integer,Row>>();
        Map<String,Integer> raw=new TreeMap<>();
        for(String source:files)try(var in=new BufferedReader(new InputStreamReader(new GZIPInputStream(Files.newInputStream(Path.of("data/"+source+".csv.gz"))),
            java.nio.charset.StandardCharsets.UTF_8))){
            in.readLine();String line;
            while((line=in.readLine())!=null){
                String[] r=line.split(",");int[] a=new int[7];
                for(int i=0;i<7;i++)a[i]=Integer.parseInt(r[i+1]);
                String key=r[0]+":"+a[0];
                if(source.equals("link_other_data"))replaced.add(key);
                else if(replaced.contains(key))continue;
                Row z=new Row(a[0],a[1],a[2]+a[4],a[3]+a[5],a[6]);
                if(abs(z.tw-z.ppp-z.diff)>2)throw new IllegalStateException("Definition of dLink");
                raw.merge(r[0],1,Integer::sum);
                inputs.computeIfAbsent(r[0],k->new TreeMap<>()).merge(z.time,z,(x,y)->x.issue<=y.issue?x:y);
            }
        }
        try(var audit=out(prefix+"audit","route,original,unique,days,accepted_days,mixed_days,accepted_times,first_mjd,last_mjd");
            var months=out(prefix+"months","route,issue,days,points");
            var fits=out(prefix+"fit","route,window,channel,line,cycles_per_day,months,days,n,cos_ps,sin_ps,amp_ps,se_cos_ps,se_sin_ps");
            var test=out(prefix+"test","route,channel,train_months,test_months,train_cos,train_sin,test_cos,test_sin,train_amp,test_amp,projection,se,tcrit,lower,pass");
            var more=out(prefix+"sensitivity","route,channel,line,train_ps,test_ps,projection_ps,perpendicular_ps,phase_change_deg,se_month,se_quarter,se_half_year");
            var shift=out(prefix+"common_axis","route,channel,projection_ps,perpendicular_ps,se_month")){
            for(var src:inputs.entrySet()){
                String route=src.getKey();var byDay=new TreeMap<Integer,Day>();var byMonth=new TreeMap<Integer,Stats>();
                for(var r:src.getValue().values())byDay.computeIfAbsent(r.time/10000,k->new Day()).obs.add(r);
                int mixed=0;
                for(var day:byDay.values()){
                    List<Row> z=day.obs;Row first=z.get(0),last=z.get(z.size()-1);
                    if(z.size()<8||last.time-first.time<6500)continue;
                    if(z.stream().anyMatch(r->r.issue!=first.issue))mixed++;
                    byMonth.computeIfAbsent(first.issue,k->new Stats()).add(day);
                }
                for(var item:byMonth.entrySet())months.printf("%s,%04d,%d,%d%n",route,item.getKey(),item.getValue().days,item.getValue().points);
                Series full=slice(byMonth,2001,2512);
                audit.printf("%s,%d,%d,%d,%d,%d,%d,%.4f,%.4f%n",route,raw.get(route),src.getValue().size(),byDay.size(),full.days,mixed,full.points,
                  src.getValue().firstKey()/1e4,src.getValue().lastKey()/1e4);
                Fit train=new Fit(slice(byMonth,2001,2212)),hold=new Fit(slice(byMonth,2301,2512));
                train.report(fits,route,"train");hold.report(fits,route,"test");new Fit(full).report(fits,route,"all");
                for(int yr=20;yr<=25;yr++){
                    Series v=slice(byMonth,yr*100+1,yr*100+12);
                    if(v.months.size()>=9)new Fit(v).report(fits,route,"20"+yr);
                }
                check(test,more,shift,route,train,hold);
            }
        }
    }
    public static void main(String[] args)throws Exception{Locale.setDefault(Locale.ROOT);run();}
}
