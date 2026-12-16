package scale;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;

/** Software latency following the final cycle, not the total wall time or processor work. */
public final class Realtime {
    static final int N=10;
    static final double T975=2.306004135204166; // Student t, 8 degrees of freedom
    static final double[] cycles=new double[N];
    static final double[] mean=new double[N],median=new double[N];
    static double unit;

    static PrintWriter output(String name,String columns) throws IOException {
        PrintWriter p=new PrintWriter("results/realtime_"+name+".csv",StandardCharsets.UTF_8);
        p.println(columns);
        return p;
    }
    static void check(boolean b){if(!b) throw new IllegalArgumentException("Invalid Fig. 4d records");}
    static void extract() throws IOException {
        var rows=Files.readAllLines(Path.of("data/realtime_markers.csv"));
        check(rows.size()==101);
        try(var w=output("durations","group,cycles_nominal,n,mean_us,sd_us,median_us,bar_us,min_us,max_us,nominal_run_us,post_over_run_pct");
            var shots=output("points","group,rank,cycles_graph,latency_us")){
            for(int i=0;i<N;i++){
                cycles[i]=pow(10,3+i/3.0);
                double[] a=new double[N];
                double bar=0;
                for(int j=0;j<N;j++){
                    double[] v=Arrays.stream(rows.get(1+N*i+j).split(",")).mapToDouble(Double::parseDouble).toArray();
                    check(v[0]==i&&v[1]==j+1);
                    unit=log(15)/(v[7]-v[8]);
                    double x=pow(10,3+3*(v[2]-v[5])/(v[6]-v[5]));
                    a[j]=20*exp(unit*(v[7]-v[3]));
                    bar=20*exp(unit*(v[7]-v[4]));
                    check(abs(x/cycles[i]-1)<.00025 && (j==0||a[j]>=a[j-1]));
                    shots.printf("%d,%d,%.6f,%.9f%n",i,j+1,x,a[j]);
                    mean[i]+=a[j]/N;
                }
                median[i]=(a[4]+a[5])/2;
                check(abs(median[i]-bar)<.011);
                double ss=0;
                for(double t:a)ss+=pow(t-mean[i],2);
                double run=cycles[i]*1.1; // nominal sampling duration; not a timing datum
                w.printf("%d,%.6f,%d,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.6f,%.8f%n",
                      i,cycles[i],N,mean[i],sqrt(ss/(N-1)),median[i],bar,a[0],a[9],run,100*mean[i]/run);
            }
        }
    }
    enum Model {
        FLAT, POWER, EXP, ADDITIVE;
        double x(int j){return this==POWER?log(cycles[j]/1000):cycles[j]/1e6;}
        double to(double a){return this==ADDITIVE?a:log(a);}
        double from(double v){return this==ADDITIVE?v:exp(v);}
    }
    record Fit(Model m,double a,double b,double sxx,double xm){
        double predict(int i){return m.from(a+b*m.x(i));}
    }
    static Fit fit(double[] data,Model m,int end,int excluded){
        double x=0,y=0,xy=0,xx=0;
        int size=0;
        for(int j=0;j<end;j++)if(j!=excluded){
            x+=m.x(j);y+=m.to(data[j]);size++;
        }
        x/=size;y/=size;
        for(int j=0;j<end;j++)if(j!=excluded){
            xy+=(m.x(j)-x)*(m.to(data[j])-y);
            xx+=pow(m.x(j)-x,2);
        }
        double b=m==Model.FLAT?0:xy/xx;
        return new Fit(m,y-b*x,b,xx,x);
    }
    static void analyse(String key,double[] data,PrintWriter models,PrintWriter details){
        for(Model m:Model.values()){
            Fit full=fit(data,m,N,-1),shorter=fit(data,m,7,-1);
            double cv=0,test=0,train=0,error=0,minB=Double.POSITIVE_INFINITY,maxB=Double.NEGATIVE_INFINITY;
            double sensitivity=0;
            for(int j=0;j<N;j++){
                Fit leave=fit(data,m,N,j);
                minB=min(minB,leave.b);maxB=max(maxB,leave.b);
                double estimate=full.predict(j),held=leave.predict(j),last=shorter.predict(j);
                cv+=pow(held-data[j],2);
                if(j>=7)test+=pow(last-data[j],2);
                train+=pow(estimate-data[j],2);
                error+=pow(m.to(data[j])-m.to(estimate),2);
                double lim=m==Model.ADDITIVE?data[j]*expm1(.1*unit):.1*unit;
                if(m!=Model.FLAT)sensitivity+=abs(m.x(j)-full.xm)/full.sxx*lim;
                details.printf("%s,%s,%d,%.9f,%.9f,%.9f,%.9f,%.12f%n",key,m,j,data[j],estimate,held,last,leave.b);
            }
            double margin=m==Model.FLAT?0:T975*sqrt(error/((N-2)*full.sxx));
            models.printf("%s,%s,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.9f,%.9f,%.9f%n",
                key,m,full.a,full.b,full.b-margin,full.b+margin,minB,maxB,sensitivity,full.predict(9)/full.predict(0),
                sqrt(train/N),sqrt(cv/N),sqrt(test/3));
        }
    }
    public static void main(String[] args) throws IOException {
        Locale.setDefault(Locale.ROOT);
        Files.createDirectories(Path.of("results"));
        extract();
        try(var models=output("models","target,model,a,b,b_low,b_high,loo_b_min,loo_b_max,max_b_shift_0p1pt,fit_ratio_1m_1k,rmse_us,loo_rmse_us,last3_rmse_us");
            var details=output("forecasts","target,model,group,observed_us,fitted_us,leave_length_out_us,from_first7_us,leave_length_out_b")){
            analyse("mean",mean,models,details);
            analyse("median",median,models,details);
        }
    }
}
