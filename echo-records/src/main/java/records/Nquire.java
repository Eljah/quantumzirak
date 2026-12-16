package records;

import java.util.*;
import java.io.*;
import java.nio.file.*;
import static java.lang.Math.*;
import static java.nio.charset.StandardCharsets.UTF_8;

/** Lower bounds on noisy classical records and on surviving phase in each preparation.
 * No slot-labelled bit strings are needed. Use natural logs for Chernoff, bits for MI. */
public final class Nquire {
    static double term(double p,double q){return p==0?0:p*log(p/q);}
    static double entropy(double p){return -(term(p,1)+term(1-p,1))/log(2);}
    static double upper(double x,long n,double budget){
        if(x>=1)return 1;
        double l=x,h=1;
        for(int i=0;i<70;i++){
            double m=(l+h)*.5;
            if(n*(term(x,m)+term(1-x,1-m))>budget)h=m;else l=m;
        }
        return h;
    }
    static double lower(double x,long n,double budget){return 1-upper(1-x,n,budget);}
    static int copies(int n,double d,double eps){
        // A reference has sum of pair errors <= (n-1)*d. Every bad copy costs > eps.
        return max(0,n-1-(int)floor((n-1)*d/eps));
    }
    static void check(boolean ok){if(!ok)throw new IllegalArgumentException("NQUIRE input");}
    record Row(String run,int n,int shots,double coh,double se,double p0,double p1,double d,double dmax){}
    static Row parse(String s){
        var v=s.split(",");
        int n=Integer.parseInt(v[1]),m=Integer.parseInt(v[2]);
        var w=Arrays.stream(v[5].split(" ")).mapToInt(Integer::parseInt).toArray();
        check(w.length==n+1&&Arrays.stream(w).sum()==m&&Arrays.stream(w).min().orElseThrow()>=0);
        double d=0,b=0;
        for(int k=0;k<=n;k++){
            double rate=2.0*k*(n-k)/(n*(n-1));d+=rate*w[k];b=max(b,rate);
        }
        double c=Double.parseDouble(v[3]),se=Double.parseDouble(v[4]);
        check(abs(c)<=1&&se>0&&se<=1/sqrt(n*m)+1e-9);
        check(abs(rint((1+c)*n*m/2)-(1+c)*n*m/2)<1e-7);
        return new Row(v[0],n,m,c,se,(double)w[0]/m,(double)w[n]/m,d/m,b);
    }
    static PrintWriter writer(String name)throws IOException{
        return new PrintWriter("results/nquire_"+name+".csv",UTF_8);
    }
    public static void main(String[] args)throws IOException{
        Locale.setDefault(Locale.ROOT);
        Files.createDirectories(Path.of("results"));
        var rows=Files.readAllLines(Path.of("data/nquire.csv")).stream().skip(1).map(Nquire::parse).toList();
        check(rows.size()==30&&rows.stream().map(Row::run).distinct().count()==6);
        double budget=log(4*rows.size()/.05);
        try(var out=writer("bounds");var counts=writer("records");var stress=writer("stress")){
            out.println("run,N,m,z_all0,z_all1,z_balance_lo,pair_error,pair_hi,C,C_lo,records10,info_per_copy_lo,trace_dist_lo,decode_plus_lo");
            counts.println("run,N,epsilon,point_records,records_lo,info_per_copy_lo,C_lo");
            stress.println("run,N,max_asymmetry,odd_leakage_hi,C_lo,observable_Z_records10,latent_Z_balance_lo,latent_Z_pair_hi,latent_records10");
            for(Row r:rows){
                int n=r.n;
                double b0=min(r.p0,r.p1),b=lower(b0,r.shots,budget);
                double u=r.dmax*upper(r.d/r.dmax,r.shots,budget);
                double c=2*lower((r.coh+1)/2,(long)n*r.shots,budget)-1;
                int k=b>=.20?copies(n,u,.1):0;
                out.printf("%s,%d,%d,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%d,%.10f,%.10f,%.10f\n",r.run,n,r.shots,
                    r.p0,r.p1,b,r.d,u,r.coh,c,k,k==0?0:entropy(b)-entropy(.1),max(0,c)/2,(1+c)/2);
                for(double e:new double[]{.05,.1,.15,.2,.25}){
                    int count=b>=.2?copies(n,u,e):0;
                    counts.printf("%s,%d,%.2f,%d,%d,%.10f,%.10f\n",r.run,n,e,b0>=.20?copies(n,r.d,e):0,count,
                            count==0?0:max(0,entropy(b)-entropy(e)),c);
                }
                for(double a:new double[]{0,.005,.01,.02,.05}){
                    // Stress model: independent classical readout errors in [0,a] per direction.
                    // Odd number of identity factors can leak into a half-period parity scan.
                    double leak=(1-pow(1-2*a,n))/2;
                    double bu=max(0,(b-a)/(1-a)),du=min(1,u/(1-2*a+2*a*a));
                    stress.printf("%s,%d,%.4f,%.10f,%.10f,%d,%.10f,%.10f,%d\n",r.run,n,a,leak,max(0,c-leak),k,
                        bu,du,bu>=.2?copies(n,du,.1):0);
                }
            }
        }
    }
}
