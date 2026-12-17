package sidere;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;
import static sidere.Transfer.*;

/** Distinguish nearby periods, with the same UTC-date means and weights as the Yb-172 analysis. */
public final class Bands {
    static final int B=9999;
    static final double OFFSET=R-1;
    final int n,days;
    final double[] t,w,y,weight;
    final int[] day;
    final double[][] base;
    Bands() throws Exception {
        List<String[]> rows=Files.readAllLines(Path.of("data/ion_runs.csv")).stream().skip(1)
                .map(x->x.split(",")).filter(x->Integer.parseInt(x[2])>0).toList();
        n=rows.size(); t=new double[n];w=new double[n];day=new int[n];
        double[] v=new double[n];
        for(int i=0;i<n;i++){
            String[] s=rows.get(i);
            t[i]=(Long.parseLong(s[0])-1643241600L)/86400.;
            w[i]=Double.parseDouble(s[2]);v[i]=Double.parseDouble(s[1])/w[i];day[i]=(int)t[i];
        }
        days=1+Arrays.stream(day).max().orElseThrow();
        weight=new double[days];
        for(int i=0;i<n;i++)weight[day[i]]+=w[i];
        y=demean(v);
        double[][] a=new double[12][];
        for(int j=0;j<12;j++)a[j]=wave((1+j%8/2)*(j<8?1:R),j);
        base=basis(a);
    }
    double[] demean(double[] a){
        double[] mean=new double[days];
        for(int i=0;i<n;i++)mean[day[i]]+=a[i]*w[i];
        for(int i=0;i<n;i++)a[i]=(a[i]-mean[day[i]]/weight[day[i]])*sqrt(w[i]);
        return a;
    }
    double[] wave(double freq,int j){
        double[] a=new double[n];
        for(int i=0;i<n;i++){
            double h=2*PI*freq*t[i];a[i]=(j%2==0)?StrictMath.cos(h):StrictMath.sin(h);
        }
        return demean(a);
    }
    double[][] columns(double offset){
        double[][] z=new double[4][];
        for(int j=0;j<4;j++)z[j]=wave((3+j/2)*(1+OFFSET*offset),j);
        return z;
    }
    double[][] project(double[][] q,double[][] z){
        double[][] x=new double[z.length][];
        for(int j=0;j<z.length;j++)x[j]=residual(q,z[j]);
        return x;
    }
    void geometry() throws Exception {
        double[][] a=basis(columns(1)),stars=project(base,a);
        double[][] anti=basis(project(base,columns(-1)));
        double[][] dr=new double[8][n];
        for(int j=0;j<8;j++){
            for(int i=0;i<n;i++){
                double h=2*PI*(1+j/2)*t[i];
                dr[j][i]=(t[i]-19)*(j%2==0?cos(h):sin(h));
            }
            dr[j]=residual(base,demean(dr[j]));
        }
        try(var out=new PrintWriter("results/bands_window.csv")){
            out.println("removed,min_norm,max_norm,max_error_factor");
            for(String label:List.of("main","main_plus_mirror","main_plus_solar_drift","mirror_after_main")){
                double[][] x=switch(label){
                    case "main" -> stars;
                    case "main_plus_mirror" -> project(anti,stars);
                    case "main_plus_solar_drift" -> project(basis(dr),stars);
                    default -> project(anti,basis(stars));
                };
                var s=extremes(x);
                out.printf(Locale.ROOT,"%s,%.10f,%.10f,%.8f%n",label,s[0],s[1],1/s[0]);
            }
        }
    }
    void scan() throws Exception {
        double[] e=residual(base,y),maxima=new double[B+1];
        int groups=(int)Arrays.stream(weight).filter(a->a>0).count();
        double[][] signs=new double[B+1][days];
        Random rng=new Random(210172L);
        for(int b=0;b<=B;b++)for(int j=0;j<days;j++)if(weight[j]>0)signs[b][j]=b==0||rng.nextBoolean()?1:-1;
        try(var out=new PrintWriter("results/bands_scan.csv");var summary=new PrintWriter("results/bands_max.csv")){
            out.println("offset,period_s,delta_rss,local_hits,local_p");
            double loc=0;
            for(int k=-48;k<=48;k++)if(k!=0){
                double offset=k/4.;
                double[][] z=basis(project(base,columns(offset))),s=new double[4][days];
                for(int j=0;j<4;j++)for(int i=0;i<n;i++)s[j][day[i]]+=z[j][i]*e[i];
                double obs=0;int hits=0;
                for(int b=0;b<=B;b++){
                    double a=0;
                    for(var row:s){double v=dot(row,signs[b]);a+=v*v;}
                    if(b==0)obs=a;
                    else if(a>=obs)hits++;
                    maxima[b]=max(maxima[b],a);
                }
                out.printf(Locale.ROOT,"%.2f,%.6f,%.10f,%d,%.4f%n",offset,86400/(1+OFFSET*offset),obs,hits,(1.+hits)/(B+1));
                if(k==4)loc=obs;
            }
            summary.println("reference,rows,days,delta_rss,draws,hits,p_scan");
            for(boolean peak:new boolean[]{true,false}){
                double obs=peak?maxima[0]:loc;
                int hits=0;for(int b=1;b<=B;b++)if(maxima[b]>=obs)hits++;
                summary.printf(Locale.ROOT,"%s,%d,%d,%.10f,%d,%d,%.4f%n",peak?"maximum":"sidereal",n,groups,obs,B,hits,(1.+hits)/(B+1));
            }
        }
    }
    // A day-matched difference cancels any stable daily waveform, including unknown harmonics.
    static void schedule() throws Exception {
        try(var out=new PrintWriter("results/bands_schedule.csv")){
            out.println("gap_days,phase3_deg,phase4_deg,gain3,gain4,min_gain,eff_pair,eff_triple");
            for(int d=1;d<=365;d++){
                double h=PI*d*OFFSET,a=2*abs(sin(3*h)),b=2*abs(sin(4*h)),g=min(a,b);
                out.printf(Locale.ROOT,"%d,%.8f,%.8f,%.10f,%.10f,%.10f,%.10f,%.10f%n",d,(3*d*OFFSET%1)*360,(4*d*OFFSET%1)*360,a,b,g,g/sqrt(2),g*g/sqrt(6));
            }
        }
    }
    static void run() throws Exception {var b=new Bands();b.geometry();b.scan();schedule();}
}
