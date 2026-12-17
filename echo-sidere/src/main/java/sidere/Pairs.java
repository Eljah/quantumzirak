package sidere;
import java.io.*;
import java.util.*;
import static java.lang.Math.*;
import static sidere.Transfer.*;

/** Use the real optical-clock cadence. Never synthesize a missing observation. */
public final class Pairs {
    record Pair(int i,int j,double minutes){}
    static void run()throws Exception{
        var data=read();
        double[] t=data.t(),y=data.y();
        try(var out=new PrintWriter("results/pairs.csv");var selected=new PrintWriter("results/pairs_index.csv")){
            out.println("gap_d,tolerance_min,pairs,early_dates,max_error_min,rms_difference_mHz,m,sun_min,sun_max,star_min,star_max");
            selected.println("gap_d,first_row,second_row,offset_min");
            for(int d:new int[]{47,52,90}){
                var a=new ArrayList<Pair>();
                for(int i=0;i<t.length;i++)for(int j=i+1;j<t.length;j++){
                    double dt=1440*(t[j]-t[i]-d);
                    if(dt>15)break;
                    if(dt>=-15)a.add(new Pair(i,j,dt));
                }
                a.sort(Comparator.comparingDouble(v->abs(v.minutes)));
                boolean[] used=new boolean[t.length];
                var pairs=new ArrayList<Pair>();
                for(Pair p:a)if(!used[p.i]&&!used[p.j]){
                    used[p.i]=used[p.j]=true;
                    pairs.add(p);
                    selected.printf(Locale.ROOT,"%d,%d,%d,%.9f%n",d,p.i+1,p.j+1,p.minutes);
                }
                for(int tol:new int[]{2,5,10,15}){
                    var seq=pairs.stream().filter(p->abs(p.minutes)<=tol).toList();
                    int n=seq.size();double ss=0;
                    var dates=new HashSet<Integer>();
                    for(Pair p:seq){
                        dates.add((int)floor(t[p.i]));
                        double dy=y[p.j]-y[p.i];ss+=dy*dy;
                    }
                    for(int m=3;m<=4;m++){
                        out.printf(Locale.ROOT,"%d,%d,%d,%d,%.8f,%.8f,%d",d,tol,n,dates.size(),abs(seq.get(n-1).minutes),sqrt(ss/n),m);
                        for(double f:new double[]{1,R}){
                            double[][] z=new double[2][n];
                            for(int i=0;i<n;i++){
                                Pair p=seq.get(i);
                                double u=2*PI*f*m*t[p.i],v=2*PI*f*m*t[p.j];
                                z[0][i]=cos(v)-cos(u);z[1][i]=sin(v)-sin(u);
                            }
                            var s=extremes(z);
                            out.printf(Locale.ROOT,",%.9f,%.9f",s[0]*sqrt(2./n),s[1]*sqrt(2./n));
                        }
                        out.println();
                    }
                }
            }
        }
    }
}
