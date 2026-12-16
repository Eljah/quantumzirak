package recheck;
import java.io.*;
import java.nio.file.*;
import java.time.*;
import java.util.*;
import static java.lang.Math.*;

/** Optional exact within-run permutation comparison for the two Hensen datasets.
 * Usage: java -cp target/echo-time-1.0.jar recheck.Delft d1.zip d2.zip target/delft
 * Data sources, credits and terms in DELFT.md. Extracted measurements stay local.
 */
public final class Delft {
    static int repeats(int[] a){
        int n=0;for(int j=1;j<a.length;j++)if(a[j]==a[j-1])n++;return n;
    }
    static void enumerate(int[] a,int k,double[] hist){
        if(k==a.length){hist[repeats(a)]++;return;}
        for(int j=k;j<a.length;j++){
            int tmp=a[j];a[j]=a[k];a[k]=tmp;
            enumerate(a,k+1,hist);
            a[k]=a[j];a[j]=tmp;
        }
    }
    static double[] conv(double[] a,double[] b){
        double[] c=new double[a.length+b.length-1];
        for(int i=0;i<a.length;i++)for(int j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];
        return c;
    }
    static void analyse(Path root,int id,PrintWriter out)throws Exception{
        var groups=new LinkedHashMap<String,List<int[]>>();var dt=new ArrayList<Double>();
        String prev="";LocalDateTime t0=null;
        for(String line:Files.readAllLines(root.resolve("delft"+id+".csv"))){
            if(line.startsWith("dataset"))continue;
            var c=line.split(",");String key=c[6]+"_"+c[7]+"_"+c[8];
            var t=LocalDateTime.parse(c[1]);
            if(key.equals(prev))dt.add(Duration.between(t0,t).toNanos()*1.e-9);
            else if(groups.containsKey(key))throw new IllegalStateException("nonconsecutive run");
            prev=key;t0=t;
            int a=Integer.parseInt(c[2]),b=Integer.parseInt(c[4]),x=Integer.parseInt(c[3]),y=Integer.parseInt(c[5]);
            groups.computeIfAbsent(key,q->new ArrayList<>()).add(new int[]{a,b,x,y,x*3+y,Integer.parseInt(c[10])});
        }
        Collections.sort(dt);int n=dt.size();double med=.5*(dt.get((n-1)/2)+dt.get(n/2));
        String[] labels={"A","B","X","Y","XY","win"};
        for(int k=0;k<labels.length;k++){
            int observed=0;double[] pmf={1};
            for(var group:groups.values()){
                int[] a=new int[group.size()];if(a.length>8)throw new IllegalStateException("large segment");
                for(int j=0;j<a.length;j++)a[j]=group.get(j)[k];
                observed+=repeats(a);double[] h=new double[a.length];enumerate(a,0,h);
                double total=Arrays.stream(h).sum();for(int j=0;j<h.length;j++)h[j]/=total;
                pmf=conv(pmf,h);
            }
            double avg=0,lo=0,hi=0;
            for(int j=0;j<pmf.length;j++){avg+=j*pmf[j];if(j<=observed)lo+=pmf[j];if(j>=observed)hi+=pmf[j];}
            double p=min(1,2*min(lo,hi));
            out.printf(Locale.ROOT,"%d,%s,%d,%d,%.6f,%d,%.6f,%.8g,%.8g%n",id,labels[k],groups.size(),n,med,observed,avg,p,min(1,p*12));
        }
    }
    public static void main(String[] a)throws Exception{
        ExtractDelft.main(a);Path p=Path.of(a[2]);
        try(var out=new PrintWriter(Files.newBufferedWriter(p.resolve("delft_checks.csv")))){
            out.println("experiment,variable,runs,adjacent_pairs,median_seconds,matching,expected,p_exact_two_sided,p_x12");
            analyse(p,1,out);analyse(p,2,out);
        }
    }
}
