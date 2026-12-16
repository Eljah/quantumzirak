package sky;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;

/** Joint solar/sidereal fit to the half-hour vector markers of Sanner et al., Fig. 2a. */
public final class Optical {
    static final int K=10, B=9999;
    static final long SEED=160317L;
    static final double DAY=86164.0905/3600;
    static final double[] PERIOD={24,12,DAY,DAY/2};
    static final String[] NAME={"solar","solar2","sidereal","sidereal2"};
    static final int[] FULL={0,1,2,3,4,5,6,7,8,9}, RED={0,1,2,3,4,5}, SID={0,1,6,7,8,9};
    static final String PREFIX="results/optical_";
    static List<String[]> input(String path)throws IOException{
        return Files.readAllLines(Path.of("data/optical_"+path+".csv")).stream().skip(1).map(v->v.split(",")).toList();
    }
    static PrintWriter out(String path,String header)throws IOException{
        var w=new PrintWriter(PREFIX+path+".csv","UTF-8"); w.println(header);return w;
    }
    record Point(double t, double y){}
    record Cal(double a,double b,double error){
        double val(double x){return (x-a)/b;}
    }
    static Cal cal(List<String[]> rows,String tag){
        double x=0,y=0,xx=0,xy=0,n=0,e=0;
        for(String[] v:rows)if(v[0].equals(tag)){
            double u=Double.parseDouble(v[1]),r=Double.parseDouble(v[2]);
            x+=u;y+=r;xx+=u*u;xy+=u*r;n++;
        }
        double b=(xy-x*y/n)/(xx-x*x/n),a=(y-b*x)/n;
        for(String[] v:rows)if(v[0].equals(tag))
            e=max(e,abs((Double.parseDouble(v[2])-a)/b-Double.parseDouble(v[1])));
        return new Cal(a,b,e);
    }
    static double[][] inv(double[][] m,int[] ix) {
        int n=ix.length;
        double[][] w=new double[n][2*n],z=new double[m.length][m.length];
        for(int i=0;i<n;i++){
            w[i][n+i]=1;for(int j=0;j<n;j++)w[i][j]=m[ix[i]][ix[j]];
        }
        for(int i=0;i<n;i++){
            int k=i;
            for(int j=i+1;j<n;j++)if(abs(w[j][i])>abs(w[k][i]))k=j;
            double[] u=w[k];w[k]=w[i];w[i]=u;
            double v=u[i];if(abs(v)<1e-12)throw new IllegalStateException("rank");
            for(int j=i;j<2*n;j++)u[j]/=v;
            for(int j=0;j<n;j++)if(i!=j){
                double h=w[j][i];
                for(int l=i;l<2*n;l++)w[j][l]-=h*u[l];
            }
        }
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)z[ix[i]][ix[j]]=w[i][n+j];return z;
    }
    static double dot(double[] a,double[] b){
        double v=0;for(int j=0;j<b.length;j++)v+=a[j]*b[j];return v;
    }
    static double[] mv(double[][] m,double[] x){
        double[] b=new double[m.length];for(int i=0;i<b.length;i++)b[i]=dot(m[i],x);return b;
    }
    static double[] row(double t){
        double[] a=new double[K];a[0]=1;a[1]=t/5000;
        for(int i=0;i<4;i++){double u=2*PI*t/PERIOD[i];a[2+2*i]=cos(u);a[3+2*i]=sin(u);}
        return a;
    }
    static class Block {
        double[][] g=new double[K][K], projection=new double[K][K];
        double[] y=new double[K],nullY;int n;
        void add(double[] x,double v){
            n++;
            for(int i=0;i<K;i++){
                y[i]+=x[i]*v;
                for(int j=0;j<K;j++)g[i][j]+=x[i]*x[j];
            }
        }
        void prepare(double[][] iv,double[] reduced){
            var score=y.clone();
            for(int i=0;i<K;i++)score[i]-=dot(g[i],reduced);
            nullY=mv(iv,score);
            for(int i=0;i<K;i++)for(int j=0;j<K;j++)projection[i][j]=dot(iv[i],g[j]);
        }
    }
    static double[][] covariance(List<Block> bs,double[] beta,int N,int[] signs){
        int G=bs.size();double[][] v=new double[K][K];double[] s=new double[K];
        for(int k=0;k<G;k++){
            var b=bs.get(k);
            for(int j=0;j<K;j++)s[j]=b.nullY[j]*(signs==null?1:signs[k])-dot(b.projection[j],beta);
            for(int j=0;j<K;j++)for(int i=0;i<K;i++)v[j][i]+=s[j]*s[i];
        }
        for(double[] r:v)for(int i=0;i<K;i++)r[i]*=G*(N-1.)/(G-1)/(N-K);return v;
    }
    static double wald(double[] beta,double[][] cov){
        return dot(beta,mv(inv(cov,new int[]{6,7,8,9}),beta));
    }
    static double amp(double[] b,int j){return hypot(b[j],b[j+1]);}
    record Est(double[] beta,double[][] cov,double[][] gram){}
    static Est fit(List<Point> pts,double block,double shift,double scale,int omitted,
                   String name,PrintWriter tests,PrintWriter coeff){
        var map=new TreeMap<Integer,Block>();Block total=new Block();
        for(Point p:pts){
            if((int)floor(p.t/24)==omitted)continue;
            double[] x=row(p.t*scale);
            map.computeIfAbsent((int)floor((p.t*scale+shift)/block),k->new Block()).add(x,p.y);
            total.add(x,p.y);
        }
        var iv=inv(total.g,FULL);
        var beta=mv(iv,total.y);
        if(name==null)return new Est(beta,null,null);
        var base=mv(inv(total.g,RED),total.y);
        var bs=new ArrayList<>(map.values());
        for(Block b:bs)b.prepare(iv,base);
        double[] delta=beta.clone();for(int j=0;j<K;j++)delta[j]-=base[j];
        var cov=covariance(bs,delta,total.n,null);
        double W=wald(beta,cov);
        int count=0;int[] signs=new int[bs.size()];
        long seed=SEED;
        for(int i=0;i<B;i++){
            Arrays.fill(delta,0);
            for(int j=0;j<bs.size();j++){
                // Fixed SplitMix64 bit stream. One sign for the whole block.
                long z=(seed+=0x9E3779B97F4A7C15L);
                z=(z^(z>>>30))*0xBF58476D1CE4E5B9L;
                z=(z^(z>>>27))*0x94D049BB133111EBL;
                signs[j]=(z^(z>>>31))<0?-1:1;
                for(int k=0;k<K;k++)delta[k]+=signs[j]*bs.get(j).nullY[k];
            }
            var boot=covariance(bs,delta,total.n,signs);
            if(wald(delta,boot)>=W)count++;
        }
        double p=(count+1.)/(B+1.);
        tests.printf("%s,%d,%d,%.0f,%.0f,%.6f,%.10f,%d,%d,%.6f,%.6f%n",
                name,total.n,bs.size(),block,shift,scale,W,count,B,p,sqrt(p*(1-p)/B));
        var noSolar=mv(inv(total.g,SID),total.y);
        for(int j=2;j<K;j+=2){
            double a=amp(beta,j),u=cov[j][j],v=cov[j+1][j+1],c=cov[j][j+1];
            // Marginal two-parameter Wald ellipse, conservative enclosing radius
            double r=sqrt(5.991464547*(u+v+hypot(u-v,2*c))/2);
            coeff.printf("%s,%s,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%s%n",name,NAME[(j-2)/2],
                    beta[j],beta[j+1],sqrt(u),sqrt(v),c,a,a/.642121,r,a+r,
                    j>=6?String.format(Locale.ROOT,"%.9f",amp(noSolar,j)):"NA");
        }
        return new Est(beta,cov,total.g);
    }
    static void window(PrintWriter out,String source,int n,double dt,double[][] gram){
        var fi=inv(gram,FULL);var si=inv(gram,SID);
        for(int j=6;j<K;j+=2){
            // omitted solar terms leak into a sidereal-only fit via the projection matrix.
            double a=dot(si[j],gram[j-4]),b=dot(si[j],gram[j-3]);
            double c=dot(si[j+1],gram[j-4]),d=dot(si[j+1],gram[j-3]);
            double u=a*a+c*c,v=b*b+d*d,w=a*b+c*d,m=(u+v)/2,r=hypot((u-v)/2,w);
            double penalty=sqrt((fi[j][j]+fi[j+1][j+1])/(si[j][j]+si[j+1][j+1]));
            out.printf("%s,%d,%.9f,%d,%.9f,%.9f,%.9f,%.9f%n",source,n,dt/24,(j-4)/2,
                    dt*(1./DAY-1./24)*((j-4)/2),sqrt(max(0,m-r)),sqrt(m+r),penalty);
        }
    }
    public static void run()throws IOException{
        Locale.setDefault(Locale.ROOT);Files.createDirectories(Path.of("results"));
        var ticks=input("ticks");Cal x=cal(ticks,"h"),y=cal(ticks,"mHz");
        var pts=new ArrayList<Point>();Set<Integer> days=new TreeSet<>();
        for(String[] v:input("bins")){
            double t=x.val(Double.parseDouble(v[1])),z=y.val(Double.parseDouble(v[2]));
            if(!pts.isEmpty()&&t<=pts.get(pts.size()-1).t)throw new IllegalStateException();
            pts.add(new Point(t,z));days.add((int)floor(t/24));
        }
        if(pts.size()!=2426)throw new IllegalStateException();
        double t0=pts.get(0).t,t1=pts.get(pts.size()-1).t;
        try(var tests=out("test","case,n,clusters,hours,shift,scale,W,exceed,B,p,mc_se");
            var coeff=out("fit","case,term,cos_mHz,sin_mHz,se_cos,se_sin,covariance,amplitude_mHz,fractional_1e18,radius95_mHz,upper95_mHz,amplitude_if_solar_omitted_mHz");
            var meta=out("axes","axis,intercept,slope,max_residual,minimum,maximum,edge_count");
            var win=out("separation","dataset,n,span_days,harmonic,beat_cycles,leak_min,leak_max,noise_multiplier");
            var loo=out("omit","day,n_dropped,first_mHz,second_mHz");
            var signal=out("inject","source,amplitude_mHz,phase_deg,first_change_mHz,second_change_mHz,no_solar_first_change_mHz,no_solar_second_change_mHz")){
            meta.printf("h,%.11f,%.11f,%.9f,%.9f,%.9f,0%n",x.a,x.b,x.error,t0,t1);
            meta.printf("mHz,%.11f,%.11f,%.9f,%.9f,%.9f,%d%n",y.a,y.b,y.error,
                pts.stream().mapToDouble(Point::y).min().orElseThrow(),pts.stream().mapToDouble(Point::y).max().orElseThrow(),
                pts.stream().filter(p->abs(p.y)>=148).count());
            var full=fit(pts,24,0,1.,-1,"main",tests,coeff);
            fit(pts,72,0,1.,-1,"three_days",tests,coeff);
            fit(pts,24,12,1.,-1,"shift_12h",tests,coeff);
            for(int h:new int[]{6,18})fit(pts,24,h,1.,-1,"day_plus_"+h,tests,coeff);
            for(int h=12;h<72;h+=12)fit(pts,72,h,1.,-1,"three_days_plus_"+h,tests,coeff);
            fit(pts,24,0,0.9999,-1,"short_scale",tests,coeff);
            fit(pts,24,0,1.0001,-1,"long_scale",tests,coeff);
            window(win,"Yb_Yb",pts.size(),t1-t0,full.gram);
            double[][] g=new double[K][K];
            for(String[] r:input("window")){
                int j=Integer.parseInt(r[4]);
                for(int k=0;k<K;k++)g[j][k]=Double.parseDouble(r[5+k]);
                if(j==9)window(win,"Yb_Sr_"+r[0],Integer.parseInt(r[1]),Double.parseDouble(r[3])-Double.parseDouble(r[2]),g);
            }
            for(int day:days){
                var e=fit(pts,24,0,1.,day,null,null,null);
                loo.printf("%d,%d,%.9f,%.9f%n",day,pts.stream().filter(p->floor(p.t/24)==day).count(),amp(e.beta,6),amp(e.beta,8));
            }
            for(int k=0;k<4;k++)for(int phi=0;phi<360;phi+=15){
                double[] z=new double[K];
                for(Point p:pts){
                    double y0=5*cos(2*PI*p.t/PERIOD[k]-toRadians(phi));double[] v=row(p.t);
                    for(int j=0;j<K;j++)z[j]+=v[j]*y0;
                }
                double[] joint=mv(inv(full.gram,FULL),z),only=mv(inv(full.gram,SID),z);
                signal.printf("%s,5,%d,%.9f,%.9f,%.9f,%.9f%n",NAME[k],phi,amp(joint,6),amp(joint,8),amp(only,6),amp(only,8));
            }
        }
    }
    public static void main(String[] args)throws IOException{run();}
}
