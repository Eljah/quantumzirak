package update;

import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Locale;
import static java.lang.StrictMath.*;

/** Three selected binary records (Fig. 4) and a separate ensemble trace (Fig. S6). */
public final class Sound {
    private static final int N=294;
    private static final double DT=11.624, D4=11.728, NB=0.0128, P0=.296, P1=.653;
    private static final String[] NAME={"A","D","G"};
    private static final int[] K={1,2,3,4,5,6,8,10,12,16,20,24,32};
    private static PrintWriter out(String tail,String header)throws Exception{
        var w=new PrintWriter(Files.newBufferedWriter(Path.of("results/sound_"+tail+".csv")));
        w.println(header);return w;
    }
    private static int group(int i,int block){return (i/block)%2;}
    // For k>1 the population is constant between simultaneous updates.
    private static double time(int i,int k,int r){return ((i+r)/k*k)*DT;}
    private record Fit(double a,double b,double tau,double train,int phase){}
    private static Fit evaluate(double[] y,int skip,int block,int hold,int k,int r,double tau){
        double sx=0,sxx=0,sy=0,syy=0,sxy=0;
        int n=0;
        for(int i=skip;i<N;i++)if(group(i,block)!=hold){
            double x=exp(-time(i,k,r)/tau);
            sx+=x;sxx+=x*x;sy+=y[i];syy+=y[i]*y[i];sxy+=x*y[i];n++;
        }
        double b=(n*sxy-sx*sy)/(n*sxx-sx*sx),a=(sy-b*sx)/n;
        return new Fit(a,b,tau,syy-a*sy-b*sxy,r);
    }
    private static Fit fit(double[] y,int skip,int block,int hold,int k){
        Fit best=null;
        for(int r=0;r<k;r++){
            double lo=100,hi=3000;
            for(int j=0;j<44;j++){
                double x=(2*lo+hi)/3,z=(lo+2*hi)/3;
                if(evaluate(y,skip,block,hold,k,r,x).train<evaluate(y,skip,block,hold,k,r,z).train)hi=z;
                else lo=x;
            }
            Fit f=evaluate(y,skip,block,hold,k,r,(lo+hi)/2);
            if(best==null||f.train<best.train)best=f;
        }
        return best;
    }
    private static double model(Fit f,int i,int k){return f.a+f.b*exp(-time(i,k,f.phase)/f.tau);}
    private static void ensemble(double[] y)throws Exception{
        try(var s=out("steps","skip,block,k,step_us,phase,tau_us,initial,floor,train_rmse,phase_hold0,phase_hold1,test_rmse");
            var curve=out("curve","index,t_us,mean,exp,hold2,hold8,hold16")){
            Fit[] fs=new Fit[33];
            for(int skip:new int[]{0,6,15,30})for(int k:K){
                Fit f=fit(y,skip,29,-1,k);
                if(skip==0)fs[k]=f;
                for(int block:new int[]{17,29,43}){
                    int[] phase=new int[2];
                    double sum=0;
                    for(int h=0;h<=1;h++){
                        Fit tr=fit(y,skip,block,h,k);
                        phase[h]=tr.phase;
                        for(int i=skip;i<N;i++)if(group(i,block)==h){
                            double err=y[i]-model(tr,i,k);
                            sum+=err*err;
                        }
                    }
                    s.printf(Locale.ROOT,"%d,%d,%d,%.3f,%d,%.4f,%.9f,%.9f,%.10f,%d,%d,%.10f%n",
                       skip,block,k,k*DT,f.phase,f.tau,f.a+f.b,f.a,sqrt(f.train/(N-skip)),phase[0],phase[1],sqrt(sum/(N-skip)));
                }
            }
            for(int i=0;i<N;i++){
                curve.printf(Locale.ROOT,"%d,%.3f,%.9f",i,i*DT,y[i]);
                for(int k:new int[]{1,2,8,16})curve.printf(Locale.ROOT,",%.10f",model(fs[k],i,k));
                curve.println();
            }
        }
    }
    private static void grid(double[] y)throws Exception{
        try(var s=out("grid","denominator,rmse_count,max_abs_count,rmse_fraction")){
            int best=0;
            double loss=1;
            for(int n=1000;n<=15000;n++){
                double sum=0,maxerr=0;
                for(double v:y){
                    double e=n*v-rint(n*v);
                    sum+=e*e;maxerr=max(maxerr,abs(e));
                }
                double rms=sqrt(sum/N);
                if(rms<loss){loss=rms;best=n;}
                if(n==8447||n==12231||rms<.02)
                    s.printf(Locale.ROOT,"%d,%.10f,%.10f,%.12e%n",n,rms,maxerr,rms/n);
            }
            if(best!=12231)throw new AssertionError("grid denominator");
        }
    }
    private static int crossings(double[] v){
        int n=0;
        for(int i=1;i<N;i++)if((v[i]>=.5)!=(v[i-1]>=.5))n++;
        return n;
    }
    private static int lastDrop(double[] v){
        for(int i=N-1;i>0;i--)if(v[i]<.5&&v[i-1]>=.5)return i;
        return -1;
    }
    private static void trajectory(int index,int[] q,double tau,PrintWriter w,PrintWriter z){
        // Thermal two-level approximation. Forward update uses data through i only.
        double change=-expm1(-(1+2*NB)*D4/tau);
        double up=change*NB/(1+2*NB),down=change-up;
        double[] f=new double[N],smooth=new double[N],pred=new double[N];
        double p=.85,score=0,baseline=0;
        for(int i=0;i<N;i++){
            p=up+(1-up-down)*p;
            pred[i]=P0+(P1-P0)*p;
            score+=pow(q[i]-pred[i],2);
            baseline+=pow(q[i]-P0-(P1-P0)*(NB/(1+2*NB)+(.85-NB/(1+2*NB))*exp(-(i+1)*D4*(1+2*NB)/tau)),2);
            p=q[i]==1?p*P1/pred[i]:p*(1-P1)/(1-pred[i]);
            f[i]=p;
        }
        // Backward likelihood includes only observations strictly after i.
        double zero=1,one=1;
        for(int i=N-1;i>=0;i--){
            smooth[i]=f[i]*one/(f[i]*one+(1-f[i])*zero);
            double a=(q[i]==1?P0:1-P0)*zero,b=(q[i]==1?P1:1-P1)*one;
            zero=((1-up)*a+up*b)/(a+b);
            one=(down*a+(1-down)*b)/(a+b);
        }
        int xf=lastDrop(f),xs=lastDrop(smooth);
        z.printf(Locale.ROOT,"%s,%.0f,%d,%d,%d,%d,%.3f,%.3f,%.10f,%.10f%n",
            NAME[index],tau,crossings(f),crossings(smooth),xf,xs,xf*D4,xs*D4,score/N,baseline/N);
        if(tau==649)for(int i=0;i<N;i++)
            w.printf(Locale.ROOT,"%s,%d,%.3f,%d,%.10f,%.10f,%.10f%n",NAME[index],i,i*D4,q[i],pred[i],f[i],smooth[i]);
    }
    public static void run()throws Exception{
        var rows=Files.readAllLines(Path.of("data/sound.csv"));
        if(rows.size()!=N+1)throw new AssertionError("rows");
        double[] y=new double[N];int[][] q=new int[3][N];
        for(int i=0;i<N;i++){
            String[] v=rows.get(i+1).split(",");
            if(Integer.parseInt(v[0])!=i||abs(Double.parseDouble(v[1])-D4*i)>.03
              ||abs(Double.parseDouble(v[5])-DT*i)>.06)throw new AssertionError("time grid");
            for(int j=0;j<3;j++)q[j][i]=Integer.parseInt(v[2+j]);
            y[i]=Double.parseDouble(v[6]);
        }
        grid(y);
        ensemble(y);
        try(var w=out("paths","panel,index,t_us,q,predict_e,forward_1,smoothed_1");
            var z=out("jumps","panel,tau_us,forward_crossings,smoothed_crossings,forward_index,smoothed_index,forward_us,smoothed_us,brier,brier_without_history")){
            for(int j=0;j<3;j++)for(double tau:new double[]{570,649,730})trajectory(j,q[j],tau,w,z);
        }
    }
    public static void main(String[] args)throws Exception{run();}
}
