package update;

import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Locale;
import static java.lang.StrictMath.*;

/** Can the rotation rate measured by final tomography also describe the voltage kernels? */
public final class Rabi {
    private static final String[] FILES={"slow","middle","fast"};
    private static final String[] OBS={"final","cov","kernel"};
    private record Peak(double f,double decay,double r2) {}
    private static final class Scan {
        final double[] t;
        final double[][] z;
        final double total,nyquist,spacing;
        final double[] c,s;
        Scan(String file,String quantity) throws Exception {
            boolean raw=quantity.equals("final");
            String path=raw?"data/rabi_means.csv":quantity.equals("cov")?"data/rabi_cov.csv":"results/qnl_kernels.csv";
            int n=raw?(file.equals("slow")?41:51):32;
            int step=raw?(file.equals("slow")?200:100):40;
            t=new double[n]; z=new double[raw?2:4][n];
            c=new double[n]; s=new double[n];
            nyquist=500./step;spacing=1000./(n*step);
            var lines=Files.readAllLines(Path.of(path));
            int[] counts=new int[2];
            for(String line:lines.subList(1,lines.size())){
                String[] a=line.split(",");
                int b="YZ".indexOf(a[1]);
                if(!file.equals(a[0])||b<0)continue;
                boolean kernel=quantity.equals("kernel");
                if(kernel&&!a[2].equals("block40"))continue;
                int j=counts[b]++;
                int ns=Integer.parseInt(a[kernel?4:2]);
                if(ns!=(raw?step*j:1440-step*j))throw new IllegalArgumentException("Unexpected time");
                t[j]=ns*.001;
                if(raw)z[b][j]=Double.parseDouble(a[4])/Double.parseDouble(a[3]);
                else for(int h=0;h<2;h++)z[2*b+h][j]=Double.parseDouble(a[(kernel?5:4)+h]);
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
        Scan[][] scans=new Scan[3][3];
        Peak[][] best=new Peak[3][3];
        try(var p=new PrintWriter(Files.newBufferedWriter(Path.of("results/rabi_profile.csv")))){
            p.println("file,observable,decay_per_us,f_mhz,r2");
            for(int i=0;i<3;i++)for(int j=0;j<3;j++){
                var scan=scans[i][j]=new Scan(FILES[i],OBS[j]);
                for(int k=0;k<=(j==0?20:0);k++){
                    Peak cur=scan.best(.05*k);
                    if(best[i][j]==null||cur.r2>best[i][j].r2)best[i][j]=cur;
                    p.printf(Locale.ROOT,"%s,%s,%.2f,%.8f,%.9f%n",FILES[i],OBS[j],cur.decay,cur.f,cur.r2);
                }
            }
        }
        try(var p=new PrintWriter(Files.newBufferedWriter(Path.of("results/rabi_fit.csv")))){
            p.println("file,observable,n_times,nyquist_mhz,spacing_mhz,decay_per_us,f_mhz,r2,r2_at_final,r2_at_other_final");
            for(int i=0;i<3;i++)for(int j=0;j<3;j++){
                Scan s=scans[i][j];Peak b=best[i][j];
                p.printf(Locale.ROOT,"%s,%s,%d,%.4f,%.8f,%.2f,%.8f,%.9f,%.9f,",FILES[i],OBS[j],s.t.length,
                        s.nyquist,s.spacing,b.decay,b.f,b.r2,s.score(best[i][0].f,b.decay));
                if(i>0)p.printf(Locale.ROOT,"%.9f",s.score(best[3-i][0].f,b.decay));
                p.println();
            }
        }
    }
    public static void main(String[] args) throws Exception {run();}
}
