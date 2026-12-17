package sidere;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;

/** Clock reanalysis. Columns are in sample space, times in mean solar days. */
public final class Transfer {
    static final double R=86400/86164.0905;
    static double dot(double[] x,double[] y) {
        double v=0;
        for(int j=0;j<x.length;j++) v+=x[j]*y[j];
        return v;
    }
    static void add(double[] x,double c,double[] y) {
        for(int i=0;i<x.length;i++) x[i]+=c*y[i];
    }
    static double[] residual(double[][] q,double[] x) {
        var r=x.clone();
        for(double[] c:q) add(r,-dot(c,r),c);
        return r;
    }
    // Modified Gram-Schmidt with a second pass. Do not overwrite inputs.
    static double[][] qr(double[][] x,double[][] r) {
        int p=x.length;
        var q=new double[p][];
        for(int j=0;j<p;j++) {
            double[] u=q[j]=x[j].clone();
            for(int pass=0;pass<2;pass++) for(int k=0;k<j;k++) {
                double c=dot(q[k],u); r[k][j]+=c; add(u,-c,q[k]);
            }
            double h=r[j][j]=sqrt(dot(u,u));
            if(!(h>1e-9)) throw new ArithmeticException("rank "+j);
            for(int i=0;i<u.length;i++)u[i]/=h;
        }
        return q;
    }
    static double[][] basis(double[][] x) {return qr(x,new double[x.length][x.length]);}
    static double[] fit(double[][] x,double[] y) {
        int p=x.length;
        double[][] r=new double[p][p],q=qr(x,r);
        double[] b=new double[p];
        for(int j=p-1;j>=0;j--){
            double a=dot(q[j],y);
            for(int k=j+1;k<p;k++)a-=r[j][k]*b[k];
            b[j]=a/r[j][j];
        }
        return b;
    }
    static double[][] design(double[] t) {
        int n=t.length;
        double[][] x=new double[18][n];
        for(int i=0;i<n;i++){
            x[0][i]=1; x[1][i]=t[i]/200;
            for(int j=0;j<8;j++){
                double a=2*PI*t[i]*(1+j%4)*(j<4?1:R);
                x[2+2*j][i]=cos(a); x[3+2*j][i]=sin(a);
            }
        }
        return x;
    }
    static double[] calibration(String key) throws Exception {
        var points=new ArrayList<double[]>();
        for(String s:Files.readAllLines(Path.of("data/optical_ticks.csv"))){
            String[] f=s.split(",");
            if(f[0].equals(key))points.add(new double[]{Double.parseDouble(f[2]), Double.parseDouble(f[1])});
        }
        int n=points.size();
        double[][] x=new double[2][n];
        double[] y=new double[n];
        for(int i=0;i<n;i++){x[0][i]=1;x[1][i]=points.get(i)[0];y[i]=points.get(i)[1];}
        return fit(x,y);
    }
    record Series(double[] t,double[] y){
        Series slice(int a,int b){return new Series(Arrays.copyOfRange(t,a,b),Arrays.copyOfRange(y,a,b));}
        int n(){return t.length;}
    }
    static Series read() throws Exception {
        double[] h=calibration("h"),v=calibration("mHz");
        var lines=Files.readAllLines(Path.of("data/optical_bins.csv"));
        double[] t=new double[lines.size()-1],y=t.clone();
        for(int i=0;i<t.length;i++){
            String[] f=lines.get(i+1).split(",");
            t[i]=(h[0]+h[1]*Double.parseDouble(f[1]))/24;
            y[i]=v[0]+v[1]*Double.parseDouble(f[2]);
            if(i>0 && t[i]<=t[i-1])throw new IOException("time");
        }
        return new Series(t,y);
    }
    static double[] error(Series train,Series test,boolean full,int remove){
        double[][] a=design(train.t),x=design(test.t);
        double[] b=fit(Arrays.copyOf(a,full?18:14),train.y);
        double[] err=test.y.clone();
        for(int j=6;j<10;j++)add(err,-b[j],x[j]);
        if(full)for(int j=14;j<18;j++)add(err,-b[j],x[j]);
        return residual(basis(Arrays.copyOf(x,remove)),err);
    }
    static Series inject(Series d,double[] wave){
        var y=d.y.clone(); var x=design(d.t);
        for(int j=0;j<4;j++)add(y,wave[j],x[14+j]);
        return new Series(d.t,y);
    }
    static void compare(String name,Series train,Series test,PrintWriter out,PrintWriter sim) {
        for(int k:new int[]{6,10}){
            double[] e=error(train,test,false,k), f=error(train,test,true,k);
            double a=sqrt(dot(e,e)/e.length),b=sqrt(dot(f,f)/e.length);
            var x=design(test.t); var q=basis(Arrays.copyOf(x,k));
            double[][] z=Arrays.copyOfRange(x,14,18);
            for(int i=0;i<4;i++)z[i]=residual(q,z[i]);
            double[] limits=extremes(z);
            out.printf(Locale.ROOT,"%s,%d,%d,%d,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f%n",name,train.n(),test.n(),k/2-1,
                test.t[0],test.t[test.n()-1],a,b,b-a,limits[0]*sqrt(2./e.length),limits[1]*sqrt(2./e.length));
            // Check exactly what synthetic wave makes it through the baseline fit.
            for(int j=0;j<4;j++)for(int sign:new int[]{-1,1}){
                double[] w=new double[4]; w[j]=sign*5;
                Series p=inject(train,w),t=inject(test,w);
                double[] u=error(p,t,false,k),v=error(p,t,true,k);
                double ss=dot(u,u)-dot(v,v);
                add(v,-1,f);add(u,-1,e);
                if(dot(v,v)>1e-12)throw new AssertionError("injected wave not transferred");
                sim.printf(Locale.ROOT,"%s,%d,%d,%s,%d,%.9f,%.9f%n",name,k/2-1,3+j/2,j%2==0?"cos":"sin",5*sign,sqrt(dot(u,u)/u.length),ss/u.length);
            }
        }
    }
    // Singular values of a small set of sample vectors via Jacobi diagonalization of the Gram matrix.
    static double[] extremes(double[][] z){
        int n=z.length;double[][] g=new double[n][n];
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)g[i][j]=dot(z[i],z[j]);
        for(int step=0;step<160;step++){
            double best=0;int p=0,q=1;
            for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(abs(g[i][j])>best){best=abs(g[i][j]);p=i;q=j;}
            if(best<1e-14)break;
            double theta=.5*atan2(2*g[p][q],g[q][q]-g[p][p]),c=cos(theta),s=sin(theta);
            for(int i=0;i<n;i++){
                double a=g[i][p],b=g[i][q];g[i][p]=a*c-b*s;g[i][q]=a*s+b*c;
            }
            for(int i=0;i<n;i++){
                double a=g[p][i],b=g[q][i];g[p][i]=a*c-b*s;g[q][i]=a*s+b*c;
            }
        }
        double l=Double.POSITIVE_INFINITY,h=0;
        for(int j=0;j<n;j++){l=min(g[j][j],l);h=max(g[j][j],h);}
        return new double[]{sqrt(max(0,l)),sqrt(h)};
    }
    static void run()throws Exception{
        Series d=read();
        int gap=1;
        for(int i=2;i<d.n();i++)if(d.t[i]-d.t[i-1]>d.t[gap]-d.t[gap-1])gap=i;
        if(gap!=94)throw new AssertionError("gap");
        int mid=(gap+d.n())/2;
        Series a=d.slice(gap,mid),b=d.slice(mid,d.n());
        try(var out=new PrintWriter("results/transfer.csv");var sim=new PrintWriter("results/transfer_added.csv")){
            out.println("case,n_fit,n_test,solar_removed,start_day,end_day,base_mHz,full_mHz,delta_mHz,min_rms_ratio,max_rms_ratio");
            sim.println("case,solar_removed,m,component,added_mHz,differential_rms_mHz,base_minus_full_mHz2");
            compare("across_gap",d.slice(gap,d.n()),d.slice(0,gap),out,sim);
            compare("forward",a,b,out,sim);compare("backward",b,a,out,sim);
        }
    }
}
