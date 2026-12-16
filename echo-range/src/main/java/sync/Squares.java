package sync;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Pair the same positions in two ways across a diamond in the chip coordinates. */
public final class Squares {
    record Site(int x,int y) implements Comparable<Site>{
        public int compareTo(Site p){return x==p.x?Integer.compare(y,p.y):Integer.compare(x,p.x);}
        Site offset(int dx,int dy){return new Site(x+dx,y+dy);}
    }
    record Edge(Site a,Site b) {
        Edge {if(a.compareTo(b)>0){Site p=a;a=b;b=p;}}
    }
    record Trial(String patch,String basis,int r){
        String set(){return !patch.equals("q6_7")?"d5":r<150?"repeat":r==250&&basis.equals("X")?"pilot":"long";}
    }
    static int num(String r){return Integer.parseInt(r);}
    static void run()throws IOException{
        var values=new LinkedHashMap<Trial,Map<Edge,Double>>();
        Site[] pos=new Site[48];
        for(String[] v:Near.rows("positions.csv"))pos[num(v[0])]=new Site(num(v[1]),num(v[2]));
        for(String[] v:Near.rows("pairs.csv.gz")){
            var trial=new Trial("q6_7",v[0],num(v[1]));
            Edge e=new Edge(pos[num(v[2])],pos[num(v[3])]);
            values.computeIfAbsent(trial,k->new HashMap<>()).put(e,(num(v[4])-num(v[5])-num(v[6])+num(v[7]))*10./(trial.r-2));
        }
        List<String> raw=Files.readAllLines(Path.of("data/direction_pairs.csv"));
        for(String line:raw.subList(1,raw.size())){
            var v=line.split(",");
            Edge e=new Edge(new Site(num(v[4]),num(v[5])),new Site(num(v[6]),num(v[7])));
            values.computeIfAbsent(new Trial(v[0],v[1],250),k->new HashMap<>()).put(e,num(v[8])*1e6/num(v[9]));
        }
        Map<String,Map<String,List<Double>>> stats=new TreeMap<>();
        try(var out=new PrintWriter("results/diamonds.csv","UTF-8");
            var summary=new PrintWriter("results/diamonds_summary.csv","UTF-8")){
            out.println("set,patch,basis,rounds,k,origin_x,origin_y,along_ppm,across_ppm,delta_ppm");
            summary.println("set,k,group,n,positive,level_pct,ppm,se,lo,hi,omit_min,omit_max");
            for(var entry:values.entrySet()){
                Trial t=entry.getKey();var map=entry.getValue();
                Set<Site> sites=new TreeSet<>();map.keySet().forEach(e->{sites.add(e.a);sites.add(e.b);});
                boolean small=t.set().equals("d5");
                for(int k=3;k<=(small?3:4);k++){
                    int seen=0;
                    for(Site a:sites){
                        Site b=a.offset(k,-k), c=a.offset(k,k), d=a.offset(2*k,0);
                        if(!sites.containsAll(List.of(b,c,d)))continue;
                        double along=(map.get(new Edge(a,b))+map.get(new Edge(c,d)))/2;
                        double across=(map.get(new Edge(a,c))+map.get(new Edge(b,d)))/2;
                        out.printf("%s,%s,%s,%d,%d,%d,%d,%.10f,%.10f,%.10f%n",t.set(),t.patch,t.basis,t.r,k,a.x,a.y,along,across,along-across);
                        if(!t.set().equals("pilot"))stats.computeIfAbsent(t.set()+","+k,s->new TreeMap<>())
                              .computeIfAbsent(small?t.patch:t.basis+t.r,s->new ArrayList<>()).add(along-across);
                        seen++;
                    }
                    if(seen!=(small?1:k==3?9:8))throw new IllegalStateException();
                }
            }
            stats.forEach((key,g)->Near.describe(summary,key+",matched",g.values().stream()
                    .map(v->v.stream().mapToDouble(Double::doubleValue).average().orElseThrow()).toList(),false));
        }
    }
}
