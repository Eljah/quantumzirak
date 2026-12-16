package records;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;
import static java.nio.charset.StandardCharsets.UTF_8;

/** Unselected IBM Kingston data. Fixed reference = leftmost character of the Z string. */
public final class Cats {
    private static final int N=100,S=40000,M=202,T=30,K=10000;
    private static final double DELTA=0.025, LOG=log(2*(N*(N-1)/2+N)/DELTA);
    private static final int[] ERR={10,20,25};
    private static int[][] load(String name, int w, int h) throws IOException {
        var lines=Files.readAllLines(Path.of("data/cats_"+name+".csv"));
        check(lines.size()==h+1);
        int[][] a=new int[h][];
        for(int i=0;i<h;i++){
            a[i]=Arrays.stream(lines.get(i+1).split(",")).mapToInt(Integer::parseInt).toArray();
            check(a[i].length==w);
            for(int x:a[i])check(x>=0);
        }
        return a;
    }
    private static PrintWriter out(String name,String header)throws IOException{
        PrintWriter out=new PrintWriter("results/cats_"+name+".csv",UTF_8);
        out.println(header);
        return out;
    }
    private static void check(boolean ok){if(!ok)throw new IllegalArgumentException("Unexpected Kingston data");}
    private static double t(double p){return p<=0?0:-p*log(p)/log(2);}
    private static double h(double p){return t(p)+t(1-p);}
    private static double d(double a,double b){return a==0?0:a*log(a/b);}
    // Chernoff bound inverted for a Bernoulli mean with known tail budget.
    private static double edge(double x,double endpoint){
        if(x==endpoint)return x;
        double a=x,b=endpoint;
        for(int j=0;j<60;j++){
            double m=(a+b)/2;
            if(S*(d(x,m)+d(1-x,1-m))<=LOG)a=m;else b=m;
        }
        return b;
    }
    private record Pair(double e,double lo,double hi,double mi){}
    private static void population()throws IOException{
        Pair[][] table=new Pair[N][N];int[] ones=new int[N];
        Arrays.fill(ones,-1);
        int[][] rows=load("pairs",6,N*(N-1)/2);
        long sum=0,disagreements=0;
        for(int[] v:rows){
            int i=v[0],j=v[1];
            check(i<j&&j<N&&table[i][j]==null&&v[2]+v[3]+v[4]+v[5]==S);
            check(ones[i]<0||ones[i]==v[4]+v[5]);
            check(ones[j]<0||ones[j]==v[3]+v[5]);
            ones[i]=v[4]+v[5];ones[j]=v[3]+v[5];
            double mi=h(ones[i]/(double)S)+h(ones[j]/(double)S);
            for(int l=2;l<6;l++)mi-=t(v[l]/(double)S);
            double e=(v[3]+v[4])/(double)S;
            table[i][j]=table[j][i]=new Pair(e,edge(e,0),edge(e,1),mi);
            disagreements+=v[3]+v[4];
        }
        for(int k:ones)sum+=k;
        int[][] w=load("weight",2,N+1);
        long total=0;
        for(int i=0;i<=N;i++){
            check(w[i][0]==i);
            total+=w[i][1];sum-=(long)i*w[i][1];disagreements-=(long)i*(N-i)*w[i][1];
        }
        check(total==S&&sum==0&&disagreements==0);
        try(var p=out("left","other_bit,mismatch,lo,hi,mutual_bits,info_lower");
            var r=out("references","bit,ones_rate,lo,hi,entropy,le10,le10_low,le10_high,le20,le20_low,le20_high,le25,le25_low,le25_high,info_gt_0p5,info_gt_0p5_low")){
            for(int i=0;i<N;i++){
                double b=ones[i]/(double)S,l=edge(b,0),u=edge(b,1),minH=min(h(l),h(u));
                int[] counts=new int[11];
                for(int j=0;j<N;j++)if(i!=j){
                    Pair f=table[i][j];
                    double lower=max(0,minH-h(min(.5,f.hi)));
                    if(i==0)p.printf("%d,%.8f,%.10f,%.10f,%.10f,%.10f\n",j,f.e,f.lo,f.hi,f.mi,lower);
                    for(int k=0;k<ERR.length;k++){
                        double limit=ERR[k]/100.;
                        if(f.e<=limit)counts[k*3]++;
                        if(f.hi<=limit)counts[k*3+1]++;
                        if(f.lo<=limit)counts[k*3+2]++;
                    }
                    if(f.mi>.5)counts[9]++;
                    if(lower>.5)counts[10]++;
                }
                r.printf("%d,%.8f,%.10f,%.10f,%.10f",i,b,l,u,h(b));
                for(int c:counts)r.print(","+c);
                r.print("\n");
            }
        }
    }
    private static double[] fourier(int[][] plus, int mask,int q){
        double x=0,y=0;
        for(int l=0;l<M;l++){
            double f=0;
            for(int a=0;a<T;a++)if(mask<0||mask==a)f+=2.0*plus[l][1+a]/K-1;
            if(mask<0)f/=T;
            double z=2*PI*q*l/M;
            x+=f*cos(z);y-=f*sin(z);
        }
        double s=q==0||2*q==M?1.0/M:2.0/M;
        return new double[]{s*x,s*y,hypot(s*x,s*y)};
    }
    private static void parity()throws IOException{
        int[][] data=load("plus",T+1,M);
        for(int i=0;i<M;i++){
            check(data[i][0]==i);for(int j=1;j<=T;j++)check(data[i][j]<=K);
        }
        try(var f=out("harmonics","harmonic,real,imag,amplitude");
            var t=out("masks","mask,real100,imag100,amplitude100");
            var u=out("global","shots_z,shots_parity,all_zero,all_one,population,amplitude100,axis_radius,amplitude_lower,amplitude_upper,mask_min,mask_max,raw_overlap_proxy")){
            for(int q=0;q<=M/2;q++){
                var a=fourier(data,-1,q);
                f.printf("%d,%.12f,%.12f,%.12f\n",q,a[0],a[1],a[2]);
            }
            double low=2, high=0;
            for(int j=0;j<T;j++){
                var a=fourier(data,j,N);
                low=min(low,a[2]);high=max(high,a[2]);
                t.printf("%d,%.12f,%.12f,%.12f\n",j,a[0],a[1],a[2]);
            }
            var a=fourier(data,-1,N);
            double radius=sqrt(4*log(4/DELTA)/(M*T*K));
            double lo=hypot(max(0,abs(a[0])-radius),max(0,abs(a[1])-radius));
            double hi=hypot(abs(a[0])+radius,abs(a[1])+radius);
            int[][] w=load("weight",2,N+1);
            double pop=(w[0][1]+w[N][1])/(double)S;
            u.printf("%d,%d,%d,%d,%.8f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f\n",
                S,M*T*K,w[0][1],w[N][1],pop,a[2],radius,lo,hi,low,high,(pop+a[2])/2);
        }
    }
    public static void main(String[] args)throws IOException{
        Locale.setDefault(Locale.ROOT);
        Files.createDirectories(Path.of("results"));
        population();parity();
    }
}
