package learn;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;

/** Does the extrapolated training budget depend on an implicit zero floor? */
public final class Floor {
    record Curve(double a,double p,double c,double loss) {
        double eval(int k){return c+a*pow(2,-k*p);}
        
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
            double sx=0, sy=0, sxy=0, sxx=0;
            for(int i=0;i<n;i++){
                double u=log(x[i]),v=log(y[i]);
                sx+=u;sy+=v;sxy+=u*v;sxx+=u*u;
            }
            double b=(n*sxy-sx*sy)/(n*sxx-sx*sx);
            return new Curve(exp((sy-b*sx)/n),-b,0,0);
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
}
