package scan;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.StrictMath.*;

/** Exploratory January controls only. No pilot cycle enters a sidereal fit. */
public final class Pilot {
    private static final class Counts {
        int lines,bright,valid,known;
        double e3;
        int[] b=new int[41],n=new int[41];
        void add(String[] row) {
            int g=Integer.parseInt(row[10]),u=Integer.parseInt(row[12]),v=Integer.parseInt(row[13]);
            lines+=Integer.parseInt(row[11]);bright+=u;valid+=v;
            if(g>=0){
                b[g]+=u;n[g]+=v;known+=v;
                e3+=Double.parseDouble(row[14]);
            }
        }
        int sum(int[] a,int g,int w){int s=0;for(int i=g;i<g+w;i++)s+=a[i];return s;}
        int eligible(){return sum(n,10,10);}
        double standardized(Counts ref,int w){
            if(w==0)return (double)bright/valid;
            double r=0;
            for(int g=10;g<20;g+=w){
                int num=sum(n,g,w);
                if(num==0)throw new IllegalStateException("No optical overlap");
                r+=(double)sum(ref.n,g,w)*sum(b,g,w)/num;
            }
            return r/ref.eligible();
        }
    }
    private static double ideal(double k,double t) {
        double x=k*t;
        double a=9+15*cos(2*x)+5*cos(6*x)+35*cos(12*x);
        double b=15*sin(2*x)+5*sin(6*x)+35*sin(12*x);
        return (a*a+b*b)/4096;
    }
    public static void run()throws Exception{
        Map<String,String[]> headers=new TreeMap<>();
        Map<String,Counts> counts=new TreeMap<>();
        var input=Files.readAllLines(Path.of("data/pilot.csv"));
        for(var line:input.subList(1,input.size())){
            String[] r=line.split(",");
            headers.putIfAbsent(r[0],r);
            counts.computeIfAbsent(r[0],f->new Counts()).add(r);
            if(r[0].startsWith("20220126"))counts.computeIfAbsent("26",f->new Counts()).add(r);
            if(r[0].startsWith("20220125")||r[0].startsWith("20220126"))counts.computeIfAbsent("25_26",f->new Counts()).add(r);
        }
        if(headers.size()!=7||counts.get("25_26").valid!=5176)throw new AssertionError();
        try(var o=new PrintWriter("results/pilot_headers.csv")){
            o.println("series,n_rep,dark_s,expected_us,recorded_us,Ut1_V,Uec1_V,pulse4672_us,dt_median_s,rows,nominal,valid,bright,p_return,valid_with_e3,e3");
            for(var entry:headers.entrySet()){
                var d=entry.getValue();var c=counts.get(d[0]);
                int n=Integer.parseInt(d[1]);
                double t=20*n*Double.parseDouble(d[3]);
                o.printf(Locale.ROOT,"%s,%d,%.2f,%.2f,%s,%s,%s,%s,%s,%d,%d,%d,%d,%.10f,%d,%.10f%n",
                        d[0],n,t/1e6,t+(10*n+1)*Double.parseDouble(d[2]),d[4],d[5],d[6],d[7],d[8],c.lines,
                        c.lines*Integer.parseInt(d[9]),c.valid,c.bright,(double)c.bright/c.valid,c.known,c.e3/c.known);
            }
        }
        try(var o=new PrintWriter("results/pilot_match.csv")){
            o.println("bin_width,source,valid_used,p_return,delta_from_27_02_pp");
            Counts ref=counts.get("20220127-02");
            for(int w:new int[]{0,2,1})for(String id:new String[]{"20220121-12","20220124-14","20220125-00","26","25_26","20220127-02","20220127-03"}){
                Counts c=counts.get(id);
                double z=c.standardized(ref,w);
                o.printf(Locale.ROOT,"%.3f,%s,%d,%.10f,%.8f%n",w/40.,id,w==0?c.valid:c.eligible(),z,100*(z-ref.standardized(ref,w)));
            }
        }
        try(var o=new PrintWriter("results/pilot_transfer.csv")){
            o.println("bin_width,source,target,kappa,ratio_model,ratio_observed,p_100,p_115,p_115_model,obs_minus_model_pp");
            Counts ref=counts.get("20220127-02");
            for(int w:new int[]{0,2,1})for(String id:new String[]{"20220125-00","26","25_26"})
                for(String dst:new String[]{"20220127-02","20220127-03"})
                    for(double k:new double[]{.10,.13,.16}){
                        double s=counts.get(id).standardized(ref,w),t=counts.get(dst).standardized(ref,w);
                        double ratio=ideal(k,1.15)/ideal(k,1);
                        o.printf(Locale.ROOT,"%.3f,%s,%s,%.2f,%.10f,%.10f,%.10f,%.10f,%.10f,%.8f%n",w/40.,id,dst,k,ratio,t/s,s,t,s*ratio,100*(t-s*ratio));
                    }
        }
    }
}
