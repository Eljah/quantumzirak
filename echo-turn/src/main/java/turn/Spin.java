package turn;

import java.io.*;
import java.util.*;
import java.nio.file.*;
import static java.lang.Math.*;

/** Sensitivity analysis of angular scans of Rb vapour magnetometers. */
public final class Spin {
    record Point(double angle,double y,double lower,double upper){}
    static double dot(double[] a,double[] b){
        double s=0;
        for(int j=0;j<a.length;j++)s+=a[j]*b[j];
        return s;
    }
    // Extremum of the weighted mean on independent color intervals.
    static double extreme(double[] x,double[] lo,double[] hi,boolean max){
        double left=x[0],right=x[x.length-1];
        for(int iter=0;iter<54;iter++){
            double mid=.5*(left+right),sum=0;
            for(int j=0;j<x.length;j++)sum+=(x[j]-mid)*((x[j]>mid)==max?hi[j]:lo[j]);
            if(sum>0)left=mid;else right=mid;
        }
        return .5*(left+right);
    }
    static Point centroid(String[] row,int power){
        double step=row[0].charAt(0)<'c'?1:.5;
        double[] x=new double[160],lo=new double[160],hi=new double[160];
        double n=0,m=0;
        for(int j=0;j<x.length;j++){
            double level=Integer.parseInt(row[j+2]);
            x[j]=(j-79.5)*step;
            lo[j]=pow((level-1)/64,power); hi[j]=pow(level/64,power);
            double w=pow((level-.5)/64,power);
            n+=w;m+=x[j]*w;
        }
        return new Point(Double.parseDouble(row[1]),m/n,extreme(x,lo,hi,false),extreme(x,lo,hi,true));
    }
    static class Fit {
        double[][] maps;
        double[] beta;
        double cv,maxh;
        Fit(List<Point> ps,int[] orders){
            int n=ps.size(),p=1+orders.length*2;
            // Column orthonormalization twice; the map satisfies maps * X = I.
            double[][] q=new double[p][n],coefs=new double[p][p];
            for(int i=0;i<p;i++){
                for(int j=0;j<n;j++){
                    double a=toRadians(ps.get(j).angle);
                    q[i][j]=i==0?1:i%2==1?cos(orders[(i-1)/2]*a):sin(orders[(i-1)/2]*a);
                }
                coefs[i][i]=1;
                for(int t=0;t<2;t++)for(int k=0;k<i;k++){
                    double d=dot(q[i],q[k]);
                    for(int j=0;j<n;j++)q[i][j]-=d*q[k][j];
                    for(int j=0;j<p;j++)coefs[i][j]-=d*coefs[k][j];
                }
                double b=sqrt(dot(q[i],q[i]));
                if(b<1e-10)throw new IllegalArgumentException("rank");
                for(int j=0;j<n;j++)q[i][j]/=b;
                for(int j=0;j<p;j++)coefs[i][j]/=b;
            }
            maps=new double[p][n];beta=new double[p];
            double[] y=ps.stream().mapToDouble(Point::y).toArray(),res=y.clone(),h=new double[n];
            for(int i=0;i<p;i++){
                double b=dot(y,q[i]);
                for(int j=0;j<n;j++){
                    res[j]-=b*q[i][j];h[j]+=q[i][j]*q[i][j];
                    for(int k=0;k<p;k++)maps[k][j]+=coefs[i][k]*q[i][j];
                }
            }
            for(int i=0;i<p;i++)beta[i]=dot(y,maps[i]);
            for(int j=0;j<n;j++){
                maxh=max(maxh,h[j]);
                cv+=pow(res[j]/(1-h[j]),2);
            }
            cv=sqrt(cv/n);
        }
    }
    static void compare(PrintWriter w,String source,int k,List<Point> ps,boolean even){
        int[] base=even?new int[]{2}:new int[]{1,2,3};
        int[] full=Arrays.copyOf(base,base.length+1); full[base.length]=4;
        Fit f0=new Fit(ps,base),f=new Fit(ps,full);
        int r=f.beta.length-2;
        double c=f.beta[r],s=f.beta[r+1],delta=0;
        if(k>0)for(int flags=0;flags<1<<ps.size();flags++){
            double x=0,y=0;
            for(int j=0;j<ps.size();j++){
                var v=ps.get(j);
                double d=(((flags>>j)&1)==0?v.lower:v.upper)-v.y;
                x+=d*f.maps[r][j];y+=d*f.maps[r+1][j];
            }
            delta=max(delta,hypot(x,y));
        }
        double gain=hypot(sqrt(dot(f.maps[r],f.maps[r])),sqrt(dot(f.maps[r+1],f.maps[r+1])));
        w.printf(Locale.ROOT,"%s,%s,%d,%s,%d,%.10f,%.10f,%.10f,%s,%.10f,%.10f,%.10f,%.10f%n",
            source,k==0?"nT":"Hz",k,even?"2":"123",ps.size(),c,s,hypot(c,s),
            k>0?String.format(Locale.ROOT,"%.10f",delta):"NA",f0.cv,f.cv,f.maxh,gain);
    }
    static PrintWriter out(String file,String head)throws IOException{
        var w=new PrintWriter(Files.newBufferedWriter(Path.of("results/spin_"+file+".csv")));
        w.println(head);return w;
    }
    public static void run()throws IOException{
        Files.createDirectories(Path.of("results"));
        try(var centers=out("centers","panel,power,angle_deg,center_Hz,color_min_Hz,color_max_Hz");
            var summary=out("fits","series,unit,power,background,n,cos4,sin4,amp4,color_vector_radius,cv_base,cv_plus4,max_leverage,noise_gain");
            var shape=out("shape","panel,cos4_difference_Hz,sin4_difference_Hz,amp4_difference_Hz");
            var closure=out("closure","phi_deg,field0_nT,field360_nT,difference_nT")){
            List<String[]> rows=Files.readAllLines(Path.of("data/spin_spectra.csv")).stream().skip(1).map(t->t.split(",")).toList();
            for(var channel:List.of("a","b","c","d")){
                var differences=new ArrayList<Point>();
                for(var r:rows)if(r[0].equals(channel)){
                    Point a=centroid(r,2),b=centroid(r,8);
                    differences.add(new Point(a.angle,b.y-a.y,0,0));
                }
                var coeff=new Fit(differences,new int[]{2,4}).beta;
                shape.printf(Locale.ROOT,"%s,%.10f,%.10f,%.10f%n",channel,coeff[3],coeff[4],hypot(coeff[3],coeff[4]));
                for(int k:new int[]{2,4,8}){
                    List<Point> pts=new ArrayList<>();
                    for(var r:rows)if(r[0].equals(channel)){
                        Point pt=centroid(r,k);pts.add(pt);
                        centers.printf(Locale.ROOT,"%s,%d,%.1f,%.10f,%.10f,%.10f%n",channel,k,pt.angle,pt.y,pt.lower,pt.upper);
                    }
                    if(pts.size()!=12)throw new IOException("spectrum size");
                    compare(summary,channel,k,pts,true);compare(summary,channel,k,pts,false);
                }
            }
            var heading=Files.readAllLines(Path.of("data/spin_heading.csv")).stream().skip(1).map(t->t.split(",")).toList();
            for(var phi:List.of("0","60","90")){
                var pts=new ArrayList<Point>();
                for(var row:heading)if(row[0].equals(phi)){
                    double theta=Double.parseDouble(row[1]),y=Double.parseDouble(row[5]);pts.add(new Point(theta,y,y,y));
                }
                if(pts.size()!=25)throw new IOException("rotation size");
                double x=pts.get(0).y,y=pts.remove(24).y;
                closure.printf(Locale.ROOT,"%s,%.9f,%.9f,%.9f%n",phi,x,y,y-x);
                compare(summary,"phi"+phi,0,pts,false);
            }
        }
    }
    public static void main(String[] args)throws IOException{run();}
}
