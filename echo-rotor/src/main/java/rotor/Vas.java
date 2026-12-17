package rotor;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;

/** Reanalysis of digitized groups from Zandomeneghi et al. Fig. 2; DAS geometry control. */
public final class Vas {
    static double d(String s){return Double.parseDouble(s);}
    static double p2(double theta){double u=cos(toRadians(theta));return (3*u*u-1)/2;}
    static double p4(double theta){double u=cos(toRadians(theta));return (35*pow(u,4)-30*u*u+3)/8;}
    static double dot(double[] x,double[] b){double z=0;for(int i=0;i<b.length;i++)z+=x[i]*b[i];return z;}
    static double[] solve(List<double[]> data,int n,double skip){
        double[][] a=new double[n][n+1];
        for(var row:data)if(row[4]!=skip)
            for(int j=0;j<n;j++)for(int k=0;k<=n;k++)a[j][k]+=row[j]*row[k==n?3:k];
        for(int j=0;j<n;j++){
            double div=a[j][j];if(abs(div)<1e-10)throw new ArithmeticException("rank");
            for(int k=j;k<=n;k++)a[j][k]/=div;
            for(int i=0;i<n;i++)if(j!=i){double w=a[i][j];for(int k=j;k<=n;k++)a[i][k]-=w*a[j][k];}
        }
        double[] b=new double[n];for(int i=0;i<n;i++)b[i]=a[i][n];return b;
    }
    static double[] axis(String key)throws IOException{
        var lines=new ArrayList<double[]>();
        for(String r:Files.readAllLines(Path.of("data/vas_ticks.csv"))){
            var t=r.split(",");if(key.equals(t[0]))lines.add(new double[]{1,d(t[1]),d(t[2]),d(t[3]),0});}
        return solve(lines,3,-1);
    }
    record Marker(String branch,double group,double x,double top,double bottom){}
    static double[] X,Y;
    static double[] point(Marker m,double y){
        var u=new double[]{1,m.x,y};
        double t=dot(u,X),value=dot(u,Y),g=switch(m.branch){case "B"->1;case "C"->-2;case "D"->-1;default->Double.NaN;};
        return new double[]{t,value,p2(t),p4(t),g};
    }
    static List<double[]> design(List<Marker> raw,String label,int mask,int type){
        var z=new ArrayList<double[]>();
        for(int i=0;i<raw.size();i++){
            var m=raw.get(i);if(m.branch.equals("F")||!label.contains(m.branch))continue;
            int sign=(mask>>i&1)*2-1;
            double y=(m.top+m.bottom)/2;
            if(type==1)y+=sign*3;
            if(type==2)y+=sign*(m.bottom-m.top)/2;
            if(type==3)y+=sign*(m.bottom-m.top+6)/2;
            double[] p=point(m,y);
            double w=label.startsWith("physical")?p[4]:1;
            z.add(new double[]{w,w*p[2],w*p[3],label.startsWith("normalized")?p[1]/p[4]:p[1],m.group});
        }
        return z;
    }
    // Two-sided t tail for a single extra term. Density under t=sqrt(df)*tan(theta) is proportional to cos^(df-1).
    static double integral(int k,double x){
        if(k==0)return x;if(k==1)return sin(x);
        return (sin(x)*pow(cos(x),k-1)+(k-1)*integral(k-2,x))/k;
    }
    static double error(List<double[]> z,double[] b,double skip){
        double e=0;for(var u:z)if(u[4]!=skip)e+=pow(dot(u,b)-u[3],2);return e;
    }
    static double cv(List<double[]> z,int n){
        double e=0;for(var u:z)e+=pow(dot(u,solve(z,n,u[4]))-u[3],2);return sqrt(e/z.size());
    }
    static double[] stats(List<double[]> z,double skip){
        int n=0;for(var u:z)if(u[4]!=skip)n++;
        var a=solve(z,2,skip);var b=solve(z,3,skip);
        double e=error(z,a,skip),f=error(z,b,skip);
        double F=max(0,(n-3)*(e/f-1)),t=atan(sqrt(F/(n-3)));
        double prob=1-integral(n-4,t)/integral(n-4,PI/2);
        return new double[]{b[2],prob,F,a[0],a[1],b[0],b[1],sqrt(e/n),sqrt(f/n)};
    }
    static PrintWriter out(String k,String h)throws IOException{
        var p=new PrintWriter(Files.newBufferedWriter(Path.of("results/vas_"+k+".csv")));p.println(h);return p;
    }
    public static void run()throws IOException{
        Locale.setDefault(Locale.ROOT);Files.createDirectories(Path.of("results"));
        X=axis("angle");Y=axis("ratio");var raw=new ArrayList<Marker>();
        try(var out=out("points","branch,group,angle_deg,ratio,p2,p4,scale,normalized_ratio")){
            for(String r:Files.readAllLines(Path.of("data/vas_marks.csv")).subList(1,26)){
                String[] s=r.split(",");var m=new Marker(s[0],d(s[1]),d(s[2]),d(s[3]),d(s[4]));raw.add(m);
                double[] p=point(m,(m.top+m.bottom)/2);
                out.printf("%s,%.1f,%.9f,%.10f,%.10f,%.10f,",m.branch,m.group,p[0],p[1],p[2],p[3]);
                if(m.branch.equals("F"))out.println("NA,NA");else out.printf("%.0f,%.10f%n",p[4],p[1]/p[4]);
            }
        }
        try(var out=out("models","model,n,angles,c4,p_nominal,F,intercept2,b2,intercept24,b24,rmse2,rmse24,cv2,cv24,min_p_drop,max_p_drop,min_c4_drop,max_c4_drop")){
            for(String k:List.of("naive_BCD","physical_BCD","normalized_BCD","naive_BD","physical_BD","physical_B","physical_C","physical_D")){
                var z=design(raw,k,0,0);var groups=new TreeSet<Double>();for(var u:z)groups.add(u[4]);
                var sp=new DoubleSummaryStatistics();var sc=new DoubleSummaryStatistics();
                for(var g:groups){var a=stats(z,g);sp.accept(a[1]);sc.accept(a[0]);}
                out.printf("%s,%d,%d",k,z.size(),groups.size());for(double v:stats(z,-1))out.printf(",%.12g",v);
                out.printf(",%.10g,%.10g,%.10g,%.10g,%.10g,%.10g%n",cv(z,2),cv(z,3),sp.getMin(),sp.getMax(),sc.getMin(),sc.getMax());
            }
        }
        try(var out=out("corners","case,variants,p_min,p_max,c4_min,c4_max,nominal_below_005")){
            for(int t=1;t<=3;t++){
                var sp=new DoubleSummaryStatistics();var sc=new DoubleSummaryStatistics();int count=0;
                for(int mask=0;mask<2048;mask++){
                    var a=stats(design(raw,"physical_B",mask,t),-1);
                    sp.accept(a[1]);sc.accept(a[0]);if(a[1]<.05) count++;
                }
                out.printf("%d,2048,%.10g,%.10g,%.10g,%.10g,%d%n",t,sp.getMin(),sp.getMax(),sc.getMin(),sc.getMax(),count);
            }
        }
        try(var out=out("das","case,first_deg,second_deg,p2_mean,p4_mean")){
            for(String r:Files.readAllLines(Path.of("data/vas_das.csv")).subList(1,4)){
                String[] x=r.split(",");double u=d(x[1]),v=d(x[2]);
                out.printf("%s,%.9f,%.9f,%.12g,%.12g%n",x[0],u,v,(p2(u)+p2(v))/2,(p4(u)+p4(v))/2);
            }
        }
    }
    public static void main(String[] args)throws IOException{run();}
}
