package speed;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.StrictMath.*;

/** Two controls for inverse-rate phase scaling. All fits use equal weights. */
public final class Geo {
    private static double[][] load(String name) throws IOException {
        return Files.readAllLines(Path.of("data/geo_"+name+".csv")).stream().skip(1)
                .map(s -> Arrays.stream(s.split(",")).mapToDouble(Double::parseDouble).toArray())
                .toArray(double[][]::new);
    }
    private static PrintWriter file(String name, String title) throws IOException {
        PrintWriter out=new PrintWriter(Files.newBufferedWriter(Path.of("results/geo_"+name+".csv")));
        out.println(title);
        return out;
    }
    record Fit(double offset, double slope, double rms) {}
    // On the retained points estimate a + b*x; block=-1 keeps all observations.
    private static Fit line(double[] x,double[] y,int group,int block) {
        double a=0,b=0,v=0,c=0,ss=0;
        int n=0;
        for(int i=0;i<x.length;i++) if(i/group!=block){
            a+=x[i]; b+=y[i]; n++;
        }
        a/=n; b/=n;
        for(int i=0;i<x.length;i++) if(i/group!=block){
            v+=(x[i]-a)*(x[i]-a); c+=(x[i]-a)*(y[i]-b);
        }
        double slope=v==0 ? 0 : c/v;
        for(int i=0;i<x.length;i++) if(i/group!=block){
            double d=y[i]-b-slope*(x[i]-a);
            ss+=d*d;
        }
        return new Fit(b-slope*a,slope,sqrt(ss/n));
    }
    private static double cv(double[] x,double[] y,int n) {
        double s=0;
        for(int i=0;i<x.length;i++) {
            Fit f=line(x,y,n,i/n);
            double e=y[i]-f.offset-f.slope*x[i];
            s+=e*e;
        }
        return sqrt(s/x.length);
    }
    private static void nv() throws IOException {
        double[][] data=load("nv");
        if(data.length!=35)throw new IOException("Expected 7 series");
        double[] delta=new double[7],shift=new double[7];
        try(var out=file("nv_fit","detuning_MHz,offset_deg,fitted_MHz,line_MHz,cv_constant_deg,cv_inverse_deg,cv_rate_deg,cv_origin_inverse_deg,slope_loo_low_MHz,slope_loo_high_MHz")){
            for(int j=0;j<7;j++){
                double[] time=new double[5],rate=new double[5],phase=new double[5];
                delta[j]=data[j*5][0];
                for(int i=0;i<5;i++){
                    double[] r=data[5*j+i];
                    if(r[0]!=delta[j] || r[1]!=200*(i+1))throw new IOException("NV order");
                    time[i]=r[1]*.001;rate[i]=1/time[i];phase[i]=r[2];
                }
                Fit f=line(time,phase,1,-1);shift[j]=f.slope/360;
                double lo=1e6,hi=-1e6,ss=0;
                for(int h=0;h<5;h++){
                    double a=line(time,phase,1,h).slope/360;
                    lo=min(lo,a);hi=max(hi,a);
                    double xy=0,xx=0;
                    for(int i=0;i<5;i++)if(i!=h){xy+=time[i]*phase[i];xx+=time[i]*time[i];}
                    double e=phase[h]-time[h]*xy/xx;
                    ss+=e*e;
                }
                out.printf(Locale.ROOT,"%.3f,%.7f,%.9f,%.8f,%.7f,%.7f,%.7f,%.7f,%.9f,%.9f%n",
                    delta[j],f.offset,shift[j],data[j*5][3],cv(new double[5],phase,1),
                    cv(time,phase,1),cv(rate,phase,1),sqrt(ss/5),lo,hi);
            }
        }
        try(var out=file("stark","omitted_series,offset_MHz,d_shift_d_detuning,rms_MHz")){
            for(int j=-1;j<7;j++){
                Fit f=line(delta,shift,1,j);
                out.printf(Locale.ROOT,"%d,%.9f,%.9f,%.9f%n",j+1,f.offset,f.slope,f.rms);
            }
        }
    }
    private static void echo() throws IOException {
        double[][] raw=load("echo"),marks=load("marks");
        if(raw.length!=1440 || marks.length!=30)throw new IOException("Map size");
        double[][] phase=new double[36][40];
        double[] t=new double[40],freq=new double[40];
        for(int i=0;i<40;i++)for(int j=0;j<36;j++){
            double[] r=raw[36*i+j];
            if(r[0]!=20+i || r[1]!=j || r[2]<0 || r[2]>246 || r[3]>=4)
                throw new IOException("Map coordinates");
            t[i]=r[0];freq[i]=1000/t[i];
            phase[j][i]=PI*(.2-2.4*(r[2]+.5)/247);
        }
        try(var out=file("slices","t_ns,rate_MHz,map_marker_rms_rad,negative_slope_k,offset_rad,mean_gamma_plus2S_rad")){
            for(int i=0;i<40;i++){
                double[] s=new double[35],p=new double[35];
                double sum=0,diff=0;int count=0;
                for(int j=0;j<35;j++){
                    s[j]=2*PI*(1-cos(PI*j/100));p[j]=phase[j][i];
                    sum+=p[j]+2*s[j];
                }
                for(double[] v:marks) if(v[0]<35){
                    int j=(int)v[0]; double e=p[j]-v[2]*PI;
                    diff+=e*e;count++;
                }
                Fit f=line(s,p,1,-1);
                out.printf(Locale.ROOT,"%.0f,%.7f,%.9f,%.9f,%.9f,%.9f%n",
                    t[i],freq[i],sqrt(diff/count),-f.slope,f.offset,sum/35);
            }
        }
        // The last column has 25 palette end-point hits. Do not use it in the main score.
        try(var out=file("blocks","first_j,last_j,heldout_times,n_cells,cv_constant_mrad,cv_inverse_mrad,cv_rate_mrad,angles_improved");
            var by=file("angles","j,theta_deg,slope_mrad_ns,heldout_times,cv_constant_mrad,cv_inverse_mrad,cv_rate_mrad")){
            for(int[] band:new int[][]{{0,34},{8,32},{0,35}})for(int n:new int[]{1,8,10,20}){
                double aa=0,bb=0,cc=0;
                int k=band[1]-band[0]+1,wins=0;
                for(int j=band[0];j<=band[1];j++){
                    double[] p=phase[j];
                    double a=1000*cv(new double[40],p,n), b=1000*cv(t,p,n), c=1000*cv(freq,p,n);
                    aa+=a*a; bb+=b*b; cc+=c*c;
                    if(b<a)wins++;
                    if(band[1]==34)by.printf(Locale.ROOT,"%d,%.1f,%.8f,%d,%.8f,%.8f,%.8f%n",j,j*1.8,1000*line(t,p,1,-1).slope,n,a,b,c);
                }
                out.printf(Locale.ROOT,"%d,%d,%d,%d,%.8f,%.8f,%.8f,%d%n",band[0],band[1],n,40*k,sqrt(aa/k),sqrt(bb/k),sqrt(cc/k),wins);
            }
        }
    }
    public static void run() throws IOException {nv();echo();}
    public static void main(String[] args) throws IOException {run();}
}
