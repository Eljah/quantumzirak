package measure;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;
import static java.nio.charset.StandardCharsets.UTF_8;

/** Fit only reconstructed conditional means, not single realizations. */
public final class Flight {
    record Fit(double center,double tau,double offset,double scale,double rms,boolean x){
        double value(double t){return offset+scale*shape(x,(t-center)/tau);}
    }
    static double shape(boolean x,double u){return x?1/cosh(u):tanh(u);}
    static Fit profile(double[] t,double[] v,boolean x,boolean zero,int drop,double c,double tau){
        int n=0;double f=0,y=0,ff=0,fy=0;
        for(int i=0;i<t.length;i++)if(i%4!=drop){
            double u=shape(x,(t[i]-c)/tau);n++;f+=u;ff+=u*u;y+=v[i];fy+=u*v[i];
        }
        double scale=zero?fy/ff:(fy-f*y/n)/(ff-f*f/n);
        double a=zero?0:(y-scale*f)/n,ss=0;
        for(int i=0;i<t.length;i++)if(i%4!=drop)ss+=pow(v[i]-a-scale*shape(x,(t[i]-c)/tau),2);
        return new Fit(c,tau,a,scale,sqrt(ss/n),x);
    }
    static Fit fit(double[] t,double[] v,boolean x,boolean zero,int drop){
        Fit best=profile(t,v,x,zero,drop,4000,1800);
        for(double step=300;step>.00001;step*=.5){
            Fit old;
            do {
                old=best;
                for(int i=-1;i<=1;i++)for(int j=-1;j<=1;j++){
                    double a=old.center+i*step,b=old.tau+j*step;
                    if(b<100||b>10000||a<0||a>12000)continue;
                    Fit cand=profile(t,v,x,zero,drop,a,b);
                    if(cand.rms<best.rms)best=cand;
                }
            }while(old!=best);
        }
        return best;
    }
    static double cross(double[] t,double[] v,boolean x,boolean zero){
        double ss=0;
        for(int q=0;q<4;q++){
            Fit f=fit(t,v,x,zero,q);
            for(int i=q;i<t.length;i+=4)ss+=pow(f.value(t[i])-v[i],2);
        }
        return sqrt(ss/t.length);
    }
    static void steps(PrintWriter out,String panel,double[] v){
        for(int k:new int[]{1,2,3,4,5,8,12}){
            double best=Double.POSITIVE_INFINITY,err=Double.POSITIVE_INFINITY;
            int phase=-1;
            // Every distinct partition obtainable for period k * sample interval.
            for(int q=0;q<k;q++){
                double ss=0,maximum=0;
                for(int start=-q;start<v.length;start+=k){
                    int l=max(0,start),r=min(v.length,start+k);
                    DoubleSummaryStatistics s=Arrays.stream(v,l,r).summaryStatistics();
                    for(int j=l;j<r;j++)ss+=pow(v[j]-s.getAverage(),2);
                    maximum=max(maximum,(s.getMax()-s.getMin())/2);
                }
                if(ss<best){phase=q;best=ss;}
                err=min(err,maximum);
            }
            out.printf("%s,%d,%d,%.9f,%.9f\n",panel,260*k,phase,sqrt(best/v.length),err);
        }
    }
    public static void main(String[] args)throws Exception{
        Locale.setDefault(Locale.ROOT);
        Files.createDirectories(Path.of("results"));
        List<String> input=Files.readAllLines(Path.of("data/flight.csv"));
        try(var summary=new PrintWriter("results/flight_fit.csv",UTF_8);
            var plot=new PrintWriter("results/flight_path.csv",UTF_8);
            var stair=new PrintWriter("results/flight_steps.csv",UTF_8)){
            summary.println("panel,n,center_z_ns,tau_z_ns,zero_z_ns,offset_z,scale_z,z_rms,z_cv_rms,center_x_ns,tau_x_ns,offset_x,scale_x,x_rms,x_cv_rms,observed_coherence_max,y_rms,witness_start_ns,witness_min_error");
            plot.println("panel,time_ns,x,y,z,x_fit,z_fit,transverse");
            stair.println("panel,period_ns,phase_index_rms,best_z_rms,best_z_max_error");
            for(String panel:List.of("b","c")){
                var rows=input.stream().filter(s->s.startsWith(panel+",")).map(s->s.split(",")).toList();
                int n=rows.size();if(n!=(panel.equals("b")?42:38))throw new IllegalArgumentException("points");
                double[] t=new double[n],x=new double[n],y=new double[n],z=new double[n];
                double maxC=0,ss=0,bound=0;int index=0;
                for(int i=0;i<n;i++){
                    var v=rows.get(i);
                    t[i]=Double.parseDouble(v[1]);x[i]=Double.parseDouble(v[2]);y[i]=Double.parseDouble(v[3]);z[i]=Double.parseDouble(v[4]);
                    if(i>0&&t[i]-t[i-1]!=260)throw new IllegalArgumentException("spacing");
                    ss+=y[i]*y[i];maxC=max(maxC,hypot(x[i],y[i]));
                    if(i>1){
                        double e=min(abs(z[i]-z[i-1]),abs(z[i-1]-z[i-2]))/2;
                        if(e>bound){bound=e;index=i-2;}
                    }
                }
                boolean zero=panel.equals("c");
                Fit a=fit(t,z,false,false,-1),b=fit(t,x,true,zero,-1);
                double mid=a.center+.5*a.tau*log((a.scale-a.offset)/(a.scale+a.offset));
                summary.printf("%s,%d,%.4f,%.4f,%.4f,%.9f,%.9f,%.9f,%.9f,%.4f,%.4f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.0f,%.9f\n",
                    panel,n,a.center,a.tau,mid,a.offset,a.scale,a.rms,cross(t,z,false,false),b.center,b.tau,b.offset,b.scale,b.rms,
                    cross(t,x,true,zero),maxC,sqrt(ss/n),t[index],bound);
                steps(stair,panel,z);
                for(int i=0;i<n;i++)plot.printf("%s,%.0f,%.6f,%.6f,%.6f,%.9f,%.9f,%.9f\n",panel,t[i],x[i],y[i],z[i],b.value(t[i]),a.value(t[i]),hypot(x[i],y[i]));
            }
        }
    }
}
