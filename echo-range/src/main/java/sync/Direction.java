package sync;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;

public final class Direction {
    record Key(int d,String patch,String basis,int r,int k) {
        String set(){return d==5?"d5":r<150?"repeat":r==250&&basis.equals("X")?"pilot":"long";}
        String unit(){return d==5?patch:basis+r;}
    }
    static class Group{
        int m,n;long a,b,den;
        void add(int dx,int dy,long numerator,long denom){
            if(den!=0 && den!=denom)throw new IllegalStateException();
            den=denom;
            if(dx+dy==0){m++;a+=numerator;}else{n++;b+=numerator;}
        }
        double along(){return a*1e6/(den*m);}
        double across(){return b*1e6/(den*n);}
    }
    static int num(String s){return Integer.parseInt(s);}
    static void run()throws IOException{
        Map<Key,Group> groups=new LinkedHashMap<>();
        int[] x=new int[48],y=new int[48];
        for(String[] r:Near.rows("positions.csv")){x[num(r[0])]=num(r[1]);y[num(r[0])]=num(r[2]);}
        for(String[] v:Near.rows("pairs.csv.gz")){
            int i=num(v[2]),j=num(v[3]),dx=x[i]-x[j],dy=y[i]-y[j];
            if(abs(dx)!=abs(dy)||abs(dx)<3)continue;
            long s=num(v[4])-num(v[5])-num(v[6])+num(v[7]);
            groups.computeIfAbsent(new Key(7,"q6_7",v[0],num(v[1]),abs(dx)),k->new Group())
                .add(dx,dy,s,100000L*(num(v[1])-2));
        }
        for(String line:Files.readAllLines(Path.of("data/direction_pairs.csv")).subList(1,2209)){
            String[] v=line.split(",");
            int dx=num(v[4])-num(v[6]),dy=num(v[5])-num(v[7]);
            if(abs(dx)!=abs(dy)||abs(dx)<3)continue;
            groups.computeIfAbsent(new Key(5,v[0],v[1],250,abs(dx)),k->new Group())
                .add(dx,dy,num(v[8]),num(v[9]));
        }
        var sums=new TreeMap<String,Map<String,List<Group>>>();
        try(var out=new PrintWriter("results/direction.csv","UTF-8")){
            out.println("d,patch,basis,rounds,k,n_sum,n_diff,along_ppm,across_ppm,delta_ppm");
            groups.forEach((q,c)->{
                if(c.m!=c.n||c.n==0)throw new IllegalStateException();
                out.printf("%d,%s,%s,%d,%d,%d,%d,%.10f,%.10f,%.10f%n",q.d,q.patch,q.basis,q.r,q.k,c.m,c.n,c.along(),c.across(),c.along()-c.across());
                if(!q.set().equals("pilot"))sums.computeIfAbsent(q.set()+","+q.k,k->new TreeMap<>()).computeIfAbsent(q.unit(),k->new ArrayList<>()).add(c);
            });
        }
        try(var out=new PrintWriter("results/direction_summary.csv","UTF-8");
            var units=new PrintWriter("results/direction_units.csv","UTF-8")){
            out.println("set,k,units,positive,along_ppm,across_ppm,delta_ppm,se,lo,hi,omit_min,omit_max");
            units.println("set,k,unit,along_ppm,across_ppm,delta_ppm");
            sums.forEach((key,g)->{
                int n=g.size();
                if(n!=(key.startsWith("d5")?4:key.startsWith("long")?11:12))throw new IllegalStateException();
                double[] delta=new double[n];double a=0,b=0;int i=0;
                for(var item:g.entrySet()){
                    List<Group> v=item.getValue();
                    if(v.size()!=(key.startsWith("d5")?2:1))throw new IllegalStateException();
                    double p=v.stream().mapToDouble(Group::along).average().orElseThrow();
                    double q=v.stream().mapToDouble(Group::across).average().orElseThrow();
                    units.printf("%s,%s,%.10f,%.10f,%.10f%n",key,item.getKey(),p,q,p-q);
                    a+=p;b+=q;delta[i++]=p-q;
                }
                double m=Near.mean(delta),se=Near.sem(delta),half=Near.T[n-1]*se;
                double lo=(m*n-Arrays.stream(delta).max().orElseThrow())/(n-1);
                double hi=(m*n-Arrays.stream(delta).min().orElseThrow())/(n-1);
                out.printf("%s,%d,%d,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f%n",key,n,Arrays.stream(delta).filter(t->t>0).count(),
                    a/n,b/n,m,se,m-half,m+half,lo,hi);
            });
        }
    }
}
