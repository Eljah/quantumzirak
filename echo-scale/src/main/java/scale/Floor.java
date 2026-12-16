package scale;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;

/** Does the extrapolated training budget depend on an implicit zero floor? */
public final class Floor {
    record Curve(double a,double p,double c,double loss) {
        double eval(int k){return c+a*pow(2,-k*p);}
        double needed(){return c>=1e-4 ? Double.POSITIVE_INFINITY:2500*pow(a/(1e-4-c),1/p);}
    }
    static Curve fitAt(double[] y,int n,double p,boolean offset){
        double sum=0,sx=0,sxx=0,sxy=0;
        for(int i=0;i<n;i++){
            double x=pow(2,-i*p);sum+=y[i];sx+=x;sxx+=x*x;sxy+=x*y[i];
        }
        double c=offset?max(0,(sum*sxx-sx*sxy)/(n*sxx-sx*sx)):0;
        double a=(sxy-c*sx)/sxx;
        if(a<0){a=0;c=offset?sum/n:0;}
        double error=0;
        for(int i=0;i<n;i++)error+=pow(y[i]-c-a*pow(2,-i*p),2);
        return new Curve(a,p,c,error);
    }
    static Curve model(double[] x,double[] y,int n,String method){
        if(method.equals("log")){
            var line=Cost.fit(x,y,0,n);
            return new Curve(exp(line.intercept()),-line.slope(),0,0);
        }
        boolean offset=method.equals("floor");
        Curve best=fitAt(y,n,.001,offset);
        for(int k=1;k<=8000;k++){
            Curve f=fitAt(y,n,k*.001,offset);
            if(f.loss<best.loss)best=f;
        }
        double lo=max(.001,best.p-.001),hi=min(8,best.p+.001);
        for(int i=0;i<70;i++){
            double t=(hi-lo)/3;
            Curve f=fitAt(y,n,lo+t,offset),g=fitAt(y,n,hi-t,offset);
            if(f.loss<best.loss)best=f;
            if(g.loss<best.loss)best=g;
            if(f.loss<g.loss)hi-=t;else lo+=t;
        }
        return best;
    }
    static String str(double x){return Double.isFinite(x)?String.format(Locale.ROOT,"%.13g",x):"NA";}
    public static void main(String[] args)throws Exception{
        Locale.setDefault(Locale.ROOT);
        var grid=new TreeMap<String,double[]>();
        for(String l:Files.readAllLines(Path.of("results/sizes_grid.csv")).subList(1,101)){
            String[] r=l.split(",");
            int k=Integer.numberOfTrailingZeros(Integer.parseInt(r[2])/2500);
            Cost.require(k<5 && Integer.parseInt(r[2])==2500*(1<<k));
            grid.computeIfAbsent(r[0]+","+r[1],s->new double[5])[k]=Double.parseDouble(r[3]);
        }
        Cost.require(grid.size()==20);
        var x=new double[]{1,2,4,8,16};
        try(var out=Cost.out("floor","L,hidden,model,train_n,A,p,c,next_mse,observed_next,abs_log_error,target_samples");
            var sums=Cost.out("learning","model,train_n,curves,mae_log,error_factor,unreachable")){
            for(String label:List.of("log","raw","floor"))for(int n=3;n<=5;n++){
                double sum=0;int miss=0;
                for(var row:grid.entrySet()){
                    var y=row.getValue();for(double a:y)Cost.require(a>0);
                    var fit=model(x,y,n,label);
                    double pred=n<5?fit.eval(n):Double.NaN,obs=n<5?y[n]:Double.NaN;
                    double err=abs(log(pred/obs));sum+=err;
                    if(!Double.isFinite(fit.needed()))miss++;
                    out.printf("%s,%s,%d,%s,%s,%s,%s,%s,%s,%s%n",row.getKey(),label,n,
                        str(fit.a),str(fit.p),str(fit.c),str(pred),str(obs),str(err),str(fit.needed()));
                }
                sums.printf("%s,%d,20,%s,%s,%d%n",label,n,str(sum/20),str(exp(sum/20)),miss);
            }
        }
    }
}
