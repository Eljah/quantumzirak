package rotor;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;

/** Fig. 8, Hempel et al. 2021. Harmonic order h in the trigger dimension is distinct from sideband m. */
public final class Phase {
    private static final int N=16;
    private static final double STEP=2*PI/N;
    private static PrintWriter output(String name, String header)throws IOException{
        var out=new PrintWriter(Files.newBufferedWriter(Path.of("results/phase_"+name+".csv")));
        out.println(header);
        return out;
    }
    private static double[] fit(double[] y,int start,int n,int h){
        double c=0,s=0;
        for(int i=start;i<start+n;i++){
            c+=y[i]*cos(STEP*i*h);
            s+=y[i]*sin(STEP*i*h);
        }
        return new double[]{2*c/n,2*s/n};
    }
    private static double predict(double[] b,int i,int h){
        return b[0]*cos(STEP*i*h)+b[1]*sin(STEP*i*h);
    }
    private static double delta(double x,double y){return 4*(x*x+y*y-4*x*y);}
    // In a half-turn the two h=4 contrasts have disjoint supports with weights +/-1/4.
    // Each lies in an independent interval. The quadratic difference has only a saddle inside.
    private static void sensitivity(double[][] data,double[] perPixel)throws IOException{
        try(var p=output("bounds","start,pixel_radius,min_mse_change,max_mse_change")){
            for(int start=0;start<=1;start++)for(double px:new double[]{0,.5,1,2}){
                double lo=0,hi=0;
                for(int m=0;m<5;m++){
                    double d=px*perPixel[m];
                    var a=fit(data[m],start,8,4);
                    var b=fit(data[m],start+8,8,4);
                    for(int j=0;j<2;j++){
                        double x=a[j], y=b[j],mn=Double.POSITIVE_INFINITY,mx=Double.NEGATIVE_INFINITY;
                        for(double u:new double[]{x-d,x+d}){
                            mn=min(mn,delta(u,max(y-d,min(y+d,2*u))));
                            for(double v:new double[]{y-d,y+d}){
                                mx=max(mx,delta(u,v));
                                mn=min(mn,delta(max(x-d,min(x+d,2*v)),v));
                            }
                        }
                        lo+=mn;hi+=mx;
                    }
                }
                p.printf(Locale.ROOT,"%d,%.1f,%.14g,%.14g%n",start,px,lo/80,hi/80);
            }
        }
    }
    public static void run()throws IOException{
        Files.createDirectories(Path.of("results"));
        double[][] data=new double[5][17];
        double[] perPixel=new double[5];
        boolean[][] seen=new boolean[5][17];
        for(String row:Files.readAllLines(Path.of("data/phase_markers.csv")).stream().skip(1).toList()){
            String[] fields=row.split(",");
            int m=Integer.parseInt(fields[0]), j=Integer.parseInt(fields[1]);
            if(seen[m+2][j])throw new IOException("Duplicate phase");
            seen[m+2][j]=true;
            double mid=(Double.parseDouble(fields[3])+Double.parseDouble(fields[4]))/2;
            double y0=Double.parseDouble(fields[5]),y1=Double.parseDouble(fields[6]);
            perPixel[m+2]=.1/(y0-y1);
            data[m+2][j]=(m==0?.6:0)+.1*(y0-mid)/(y0-y1);
        }
        sensitivity(data,perPixel);
        try(var harmonic=output("harmonics","ssb,start,h,cos,sin,amplitude,peak_deg_mod_period");
            var cv=output("transfer","ssb,start,mean,closure_signed,rms_mean,rms_h2,rms_h24");
            var traces=output("traces","ssb,index,deg,t1_us,intensity,opposite_mean,opposite_h2,opposite_h24");
            var total=output("summary","start,n,better_h2_than_mean,better_h24_than_h2,rms_mean,rms_h2,rms_h24")){
            for(int start=0;start<=1;start++){
                int win2=0,win4=0;
                double r0=0,r2=0,r4=0;
                for(int m=-2;m<=2;m++){
                    for(boolean flag:seen[m+2])if(!flag)throw new IOException("Missing phase");
                    double[] y=data[m+2];
                    for(int h=1;h<=7;h++){
                        double[] b=fit(y,start,N,h);
                        double peak=toDegrees(atan2(b[1],b[0]));
                        harmonic.printf(Locale.ROOT,"%d,%d,%d,%.12f,%.12f,%.12f,%.10f%n",m,start,h,b[0],b[1],hypot(b[0],b[1]),(peak+360)%360/h);
                    }
                    double s0=0,s2=0,s4=0;
                    for(int side=0;side<2;side++){
                        int train=start+(1-side)*8, test=start+side*8;
                        double a=fit(y,train,8,0)[0]/2;
                        double[] b=fit(y,train,8,2),d=fit(y,train,8,4);
                        for(int i=test;i<test+8;i++){
                            double f2=a+predict(b,i,2),f4=f2+predict(d,i,4);
                            s0+=pow(y[i]-a,2);s2+=pow(y[i]-f2,2);s4+=pow(y[i]-f4,2);
                            if(start==0)traces.printf(Locale.ROOT,"%d,%d,%.2f,%.9f,%.12f,%.12f,%.12f,%.12f%n",m,i,i*22.5,i*1e6/(N*5500),y[i],a,f2,f4);
                        }
                    }
                    cv.printf(Locale.ROOT,"%d,%d,%.12f,%.12f,%.12f,%.12f,%.12f%n",m,start,fit(y,start,N,0)[0]/2,y[16]-y[0],sqrt(s0/N),sqrt(s2/N),sqrt(s4/N));
                    if(s2<s0)win2++;
                    if(s4<s2)win4++;
                    r0+=s0;r2+=s2;r4+=s4;
                }
                total.printf(Locale.ROOT,"%d,80,%d,%d,%.12f,%.12f,%.12f%n",start,win2,win4,sqrt(r0/80),sqrt(r2/80),sqrt(r4/80));
            }
        }
    }
    public static void main(String[] args)throws IOException{run();}
}
