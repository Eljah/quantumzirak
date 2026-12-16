package sky;
import java.io.*;
import java.util.*;
import static java.lang.Math.*;

/** Geometry only. How well can sidebands of an ordinary solar clock reproduce a sidereal tone? */
public final class Alias {
    static double dot(double[] a,double[] b){
        double z=0;for(int i=0;i<a.length;i++)z+=a[i]*b[i];return z;
    }
    static double[] residual(List<double[]> base,double[] original){
        double[] x=original.clone();
        for(int pass=0;pass<2;pass++)for(var col:base){
            double a=dot(col,x);for(int j=0;j<x.length;j++)x[j]-=a*col[j];
        }
        return x;
    }
    static void add(List<double[]> base,double[] y){
        var x=residual(base,y);double n=sqrt(dot(x,x));if(n<1e-9)throw new IllegalArgumentException();
        for(int i=0;i<x.length;i++)x[i]/=n;base.add(x);
    }
    static double[] tone(double[] days,double frequency,boolean sine){
        double[] z=new double[days.length];
        for(int i=0;i<z.length;i++){
            double a=2*PI*frequency*days[i];
            z[i]=sine?sin(a):cos(a);
        }
        return z;
    }
    static void addFreq(List<double[]> base,double[] t,double f){
        add(base,tone(t,f,false));add(base,tone(t,f,true));
    }
    public static void main(String[] args)throws IOException{Locale.setDefault(Locale.ROOT);run();}
    static void run()throws IOException{
        var cal=Optical.cal(Optical.input("ticks"),"h");
        double[] t=Optical.input("bins").stream().mapToDouble(v->cal.val(Double.parseDouble(v[1]))/24).toArray();
        double df=86400./86164.0905-1;
        try(var out=new PrintWriter("results/alias_window.csv","UTF-8")){
            out.println("harmonic,max_seasonal_order,days_per_season,base_size,min_residual_rms,max_residual_rms,identity_max_abs");
            for(int m=1;m<=4;m++){
                List<double[]> base=new ArrayList<>();
                add(base,tone(t,0,false));add(base,t);
                for(int j=1;j<=4;j++)addFreq(base,t,j);
                double[] u=tone(t,m*(1+df),false),v=tone(t,m*(1+df),true);
                double error=0;
                for(int i=0;i<t.length;i++){
                    double a=2*PI*m*t[i],b=2*PI*m*df*t[i];
                    error=max(error,abs(u[i]-cos(a)*cos(b)+sin(a)*sin(b)));
                    error=max(error,abs(v[i]-sin(a)*cos(b)-cos(a)*sin(b)));
                }
                // Whiten the two target columns before projection. Extremes run over all phases.
                List<double[]> columns=new ArrayList<>();add(columns,u);add(columns,v);
                for(int k=0;k<=m;k++){
                    if(k>0){addFreq(base,t,m+k*df);addFreq(base,t,m-k*df);}
                    double[] a=residual(base,columns.get(0)),b=residual(base,columns.get(1));
                    double aa=dot(a,a),bb=dot(b,b),ab=dot(a,b),h=hypot(aa-bb,2*ab);
                    double min=sqrt(max(0,.5*(aa+bb-h))),max=sqrt(max(0,.5*(aa+bb+h)));
                    out.printf("%d,%d,%.8f,%d,%.12g,%.12g,%.12g%n",m,k,k==0?0:1/(df*k),base.size(),min,max,error);
                    if(k==m&&max>1e-8)throw new IllegalStateException("identity");
                }
            }
        }
    }
}
