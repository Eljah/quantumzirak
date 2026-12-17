package residual;

import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Locale;
import static java.lang.StrictMath.*;

/** Joint damped-sinusoid fits to final Y and Z fractions, as in release 24. */
public final class Rabi {
    static final String[] FILES={"0.0014","0.0034","0.0055","0.0075","0.0103","0.0171"};
    private record Peak(double f,double decay,double r2) {}
    private static final class Scan {
        final double[] t;
        final double[][] z;
        final double total,nyquist;
        final double[] c,s;
        Scan(String file) throws Exception {
            int step=file.equals("0.0103")||file.equals("0.0171")?100:200;
            int n=step==100?51:41;
            t=new double[n];z=new double[2][n];
            c=new double[n];s=new double[n];
            nyquist=500./step;
            var lines=Files.readAllLines(Path.of("data/means.csv"));
            int[] counts=new int[2];
            for(String line:lines.subList(1,lines.size())){
                String[] a=line.split(",");
                int b="YZ".indexOf(a[1]);
                if(!file.equals(a[0])||b<0)continue;
                int j=counts[b]++;
                int ns=Integer.parseInt(a[2]);
                if(ns!=step*j)throw new IllegalArgumentException("Unexpected time");
                t[j]=ns*.001;
                z[b][j]=Double.parseDouble(a[4])/Double.parseDouble(a[3]);
            }
            if(counts[0]!=n||counts[1]!=n)throw new IllegalArgumentException("Missing row");
            double sum=0;
            for(double[] a:z){
                double mean=0;
                for(double x:a)mean+=x/n;
                for(int j=0;j<n;j++){a[j]-=mean;sum+=a[j]*a[j];}
            }
            total=sum;
        }
        // Eliminate an independent constant for each channel by demeaning both columns.
        double score(double freq,double decay){
            double ac=0,as=0,cc=0,ss=0,cs=0,captured=0;
            for(int j=0;j<t.length;j++){
                double arg=t[j]*2*PI*freq,e=exp(-decay*t[j]);
                ac+=(c[j]=e*cos(arg))/t.length;
                as+=(s[j]=e*sin(arg))/t.length;
            }
            for(int j=0;j<t.length;j++){
                c[j]-=ac;s[j]-=as;
                cc+=c[j]*c[j];ss+=s[j]*s[j];cs+=c[j]*s[j];
            }
            double det=cc*ss-cs*cs;
            if(!(det>0))throw new IllegalArgumentException("Degenerate time basis");
            for(double[] a:z){
                double q=0,r=0;
                for(int j=0;j<t.length;j++){q+=a[j]*c[j];r+=a[j]*s[j];}
                captured+=(ss*q*q-2*cs*q*r+cc*r*r)/det;
            }
            return captured/total;
        }
        Peak best(double decay){
            final double h=.005;
            int k=(int)round(nyquist/h)-1, idx=1;
            double best=-1;
            for(int j=1;j<=k;j++){
                double val=score(j*h,decay);
                if(val>best){idx=j;best=val;}
            }
            double lo=h*max(1,idx-1),hi=h*min(k,idx+1);
            if(idx==1||idx==k)return new Peak(idx*h,decay,best);
            for(int j=0;j<42;j++){
                double l=(2*lo+hi)/3,r=(lo+2*hi)/3;
                if(score(l,decay)>score(r,decay))hi=r;else lo=l;
            }
            double f=(lo+hi)*.5;
            return new Peak(f,decay,score(f,decay));
        }
    }

    public static void run() throws Exception {
        try(var w=new PrintWriter(Files.newBufferedWriter(Path.of("results/rabi.csv")))){
            w.println("file,f_mhz,decay,r2");
            for(String file:FILES){
                var scan=new Scan(file);
                Peak best=null;
                for(int k=0;k<=20;k++){
                    Peak p=scan.best(.05*k);
                    if(best==null||p.r2>best.r2)best=p;
                }
                w.printf(Locale.ROOT,"%s,%.8f,%.2f,%.9f%n",file,best.f,best.decay,best.r2);
            }
        }
    }
    public static void main(String[] args)throws Exception{run();}
}
