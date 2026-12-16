package recheck;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;
import static recheck.TimeSeries.*;

/** Within-device changes only. No pooling across protocols or distinct chips. */
public final class Parallel {
    static double median(double[] x) {
        double[] y=x.clone();Arrays.sort(y);
        return .5*(y[(y.length-1)/2]+y[y.length/2]);
    }
    public static void main(String[] args)throws Exception{
        Locale.setDefault(Locale.ROOT);Files.createDirectories(OUT);
        var groups=new LinkedHashMap<String,List<double[]>>();
        try(var w=csv("parallel_pairs","device,metric,parallel,Q,separate,joint,difference,ratio,se_assuming_independence,min_se,max_se");
            var t=csv("parallel","device,n_qubits,increased,decreased,mean_separate,mean_joint,mean_change,median_change,median_ratio,leave_one_min_mean_change,leave_one_max_mean_change")){
            for(String line:Files.readAllLines(DATA.resolve("parallel.csv"))){
                if(line.startsWith("device,"))continue;
                var a=line.split(",");double l=Double.parseDouble(a[4]),r=Double.parseDouble(a[6]);
                double sl=Double.parseDouble(a[5]),sr=Double.parseDouble(a[7]);
                var v=groups.computeIfAbsent(a[0],k->new ArrayList<>());
                check(l>0&&r>0&&a[3].equals("Q"+(v.size()+1)),"benchmark order");
                v.add(new double[]{l,r});
                w.printf("%s,%s,%s,%s,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g%n",a[0],a[1],a[2],a[3],
                         l,r,r-l,r/l,hypot(sl,sr),abs(sl-sr),sl+sr);
            }
            for(var row:groups.entrySet()){
                var q=row.getValue();int n=q.size(),up=0,down=0;double l=0,r=0;
                var d=new double[n];var ratio=new double[n];
                for(int k=0;k<n;k++){
                    var pair=q.get(k);l+=pair[0];r+=pair[1];
                    ratio[k]=pair[1]/pair[0];d[k]=pair[1]-pair[0];
                    if(d[k]>0)up++;if(d[k]<0)down++;
                }
                double lo=1,hi=-1;
                for(double a:d){double t0=(r-l-a)/(n-1);lo=min(lo,t0);hi=max(hi,t0);}
                t.printf("%s,%d,%d,%d,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g%n",
                    row.getKey(),n,up,down,l/n,r/n,(r-l)/n,median(d),median(ratio),lo,hi);
            }
            check(groups.size()==4&&groups.get("Oxford").size()==16,"RB coverage");
        }
    }
}
