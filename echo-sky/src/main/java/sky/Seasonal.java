package sky;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;

/** Exploratory robustness of the daily-cluster Wald envelope to annual sidebands. */
public final class Seasonal {
    record Line(int solar,int side) {
        double frequency(){return solar/24.0+side*(1/Cubic.DAY-1/24.0);}
    }
    static List<Line> lines(int k){
        var terms=new LinkedHashSet<Line>();
        for(int m=1;m<=4;m++)terms.add(new Line(m,0));
        for(int m=1;m<=2;m++)terms.add(new Line(m,m));
        for(int m=1;m<=4;m++)for(int j=1;j<=k;j++){
            terms.add(new Line(m,j));terms.add(new Line(m,-j));
        }
        for(int m=3;m<=4;m++)if(!terms.add(new Line(m,m)))
            throw new IllegalArgumentException("A target frequency is indistinguishable from a nuisance term");
        return new ArrayList<>(terms);
    }
    static void fit(List<Cubic.Point> points,int k,PrintWriter out){
        var terms=lines(k);
        final int n=points.size(),p=2+2*terms.size(),h=p-4;
        double[][] x=new double[n][p],gram=new double[p][p];
        double[] xy=new double[p];
        for(int i=0;i<n;i++){
            var pt=points.get(i);double[] v=x[i];
            v[0]=1;v[1]=pt.t()/5000.;
            for(int j=0;j<terms.size();j++){
                double arg=2*PI*pt.t()*terms.get(j).frequency();
                v[2+2*j]=cos(arg);v[3+2*j]=sin(arg);
            }
            for(int a=0;a<p;a++){
                xy[a]+=pt.y()*v[a];
                for(int b=0;b<p;b++)gram[a][b]+=v[a]*v[b];
            }
        }
        double[][] inv=Cubic.inverse(gram,p);double[] beta=Cubic.mul(inv,xy);
        var days=new TreeMap<Integer,double[]>();
        for(int i=0;i<n;i++){
            var pt=points.get(i);double e=pt.y()-Cubic.dot(x[i],beta);
            double[] score=days.computeIfAbsent((int)floor(pt.t()/24),j->new double[4]);
            for(int j=0;j<4;j++)score[j]+=Cubic.dot(inv[h+j],x[i])*e;
        }
        int g=days.size();
        double[][] v=new double[4][4];
        for(double[] score:days.values())for(int i=0;i<4;i++)for(int j=0;j<4;j++)
            v[i][j]+=score[i]*score[j];
        for(double[] row:v)for(int j=0;j<4;j++)row[j]*=g/(g-1.)*((n-1.)/(n-p));
        double a3=hypot(beta[h],beta[h+1]),a4=hypot(beta[h+2],beta[h+3]);
        double norm=hypot(a3,a4),radius=sqrt(Cubic.CHI*Cubic.eig(v)),hi=norm+radius;
        double gain=Cubic.shape(.5).low(),bound=hi/gain;
        out.printf("%d,%d,%d,%d,%d,%.10f,%.10f,%.10f,%.10f,%.10f,%.12f,%.10f,%.10f%n",
            k,terms.size(),p,n,g,a3,a4,norm,radius,hi,gain,bound,bound/.642121);
    }
    public static void run()throws IOException{
        Locale.setDefault(Locale.ROOT);Files.createDirectories(Path.of("results"));
        var h=Cubic.axis("h");var y=Cubic.axis("mHz");
        List<Cubic.Point> pts=new ArrayList<>();
        for(String[] row:Cubic.read("bins"))pts.add(new Cubic.Point(h.value(row[1]),y.value(row[2])));
        if(pts.size()!=2426)throw new IOException("bin count");
        try(var w=new PrintWriter("results/seasonal.csv","UTF-8")){
            w.println("k,unique_lines,parameters,n,clusters,amplitude3_mHz,amplitude4_mHz,norm_mHz,radius95_mHz,upper95_mHz,min_gain_box30,g95_box30_mHz,g95_box30_fractional_1e18");
            for(int k=0;k<=2;k++)fit(pts,k,w);
        }
    }
    public static void main(String[] args)throws IOException{run();}
}
