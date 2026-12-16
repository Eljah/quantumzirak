package sync;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import static java.lang.Math.*;

/** Offline analysis of the sufficient counts produced by Extract. */
public final class Near {
    static final String[] BANDS={"near","mid1","mid2","mid3","far"};
    static final String HEAD="basis,rounds,lag,band,pairs,denom,same,shifted,crossSame,crossShifted,ppm";
    static final int[] n=new int[5],x=new int[48],y=new int[48];
    record Series(String basis,int r) {
        String set(){return r<150?"repeat":r==250&&basis.equals("X")?"pilot":"long";}
        Series(String[] v){this(v[0],Integer.parseInt(v[1]));}
        String csv(){return basis+","+r;}
    }
    record Pair(int i,int j) {
        int d2(){int dx=x[i]-x[j],dy=y[i]-y[j];return dx*dx+dy*dy;}
        int band(){int d=d2();return d==2?0:d<16?1:d<36?2:d<64?3:4;}
        boolean selected(){return x[i]==4 && y[i]==12 && x[j]==10 && y[j]==6;}
    }
    record Cell(Series s,int lag,int band){}
    record Counts(long denom,long a,long b,long c,long d){
        static final Counts ZERO=new Counts(0,0,0,0,0);
        Counts(String[] v,long denom){this(denom,Long.parseLong(v[v.length-4]),Long.parseLong(v[v.length-3]),
                                          Long.parseLong(v[v.length-2]),Long.parseLong(v[v.length-1]));}
        Counts plus(Counts z){return new Counts(denom+z.denom,a+z.a,b+z.b,c+z.c,d+z.d);}
        Counts minus(Counts z){return new Counts(denom-z.denom,a-z.a,b-z.b,c-z.c,d-z.d);}
        double ppm(){return 1e6*(a-b-c+d)/denom;}
        void row(PrintWriter o,Series s,int lag,String band,int pairs){
            o.printf("%s,%d,%s,%d,%d,%d,%d,%d,%d,%.11f%n",s.csv(),lag,band,pairs,denom,a,b,c,d,ppm());
        }
    }
    static List<String[]> rows(String name)throws IOException{
        InputStream in=Files.newInputStream(Path.of("data/near_"+name));
        if(name.endsWith("gz"))in=new GZIPInputStream(in);
        try(var reader=new BufferedReader(new InputStreamReader(in,java.nio.charset.StandardCharsets.UTF_8))){
            return reader.lines().skip(1).map(s->s.split(",")).toList();
        }
    }
    static PrintWriter writer(String file,String header)throws IOException{
        PrintWriter out=new PrintWriter(Files.newBufferedWriter(Path.of("results/near_"+file+".csv")));
        out.println(header);return out;
    }
    // t_{df, .975} by df, t_{11,.9875} for the two replication questions
    static final double[] T={0,12.706204736,4.302652730,3.182446305,2.77644510520,2.57058183564,
            2.446911851,2.364624252,2.306004135,2.262157163,2.22813885199,2.20098516009};
    static double mean(double[] d){return Arrays.stream(d).average().orElseThrow();}
    static double sem(double[] d){
        double m=mean(d);return sqrt(Arrays.stream(d).map(v->(v-m)*(v-m)).sum()/(d.length*(d.length-1.)));
    }
    static void describe(PrintWriter out,String label,Collection<Double> coll,boolean adjust){
        double[] d=coll.stream().mapToDouble(z->z).toArray();double m=mean(d),s=sem(d);
        double q=adjust?2.593092682539364:T[d.length-1];
        if(adjust&&d.length!=12)throw new IllegalArgumentException();
        double lo=Double.POSITIVE_INFINITY,hi=-lo;
        for(double a:d){double z=(d.length*m-a)/(d.length-1);lo=min(lo,z);hi=max(hi,z);}
        out.printf("%s,%d,%d,%.1f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f%n",label,d.length,Arrays.stream(d).filter(v->v>0).count(),
            adjust?97.5:95.,m,s,m-q*s,m+q*s,lo,hi);
    }
    static void details(PrintWriter out,String label,Map<Series,Double> data,boolean adjust){
        describe(out,label+",all",data.values(),adjust);
        for(String basis:List.of("X","Z")){
            List<Double> v=new ArrayList<>();
            data.forEach((s,a)->{if(s.basis.equals(basis))v.add(a);});
            describe(out,label+","+basis,v,false);
        }
        Map<Integer,List<Double>> byR=new TreeMap<>();
        data.forEach((s,v)->byR.computeIfAbsent(s.r,k->new ArrayList<>()).add(v));
        List<Double> complete=byR.values().stream().filter(v->v.size()==2).map(v->(v.get(0)+v.get(1))/2).toList();
        describe(out,label+",paired_lengths",complete,false);
    }
    public static void run()throws IOException{
        Arrays.fill(n,0);
        for(var v:rows("positions.csv")){
            int k=Integer.parseInt(v[0]); x[k]=Integer.parseInt(v[1]);y[k]=Integer.parseInt(v[2]);
        }
        List<Pair> pairs=new ArrayList<>();
        for(int i=0;i<48;i++)for(int j=i+1;j<48;j++){
            Pair p=new Pair(i,j);pairs.add(p);n[p.band()]++;
        }
        if(!Arrays.equals(n,new int[]{72,258,380,242,176}))throw new IllegalStateException();
        Map<Cell,Counts> tab=new LinkedHashMap<>(),check=new HashMap<>();
        Map<Series,Counts> peak=new LinkedHashMap<>(),special=new LinkedHashMap<>(),sameRadius=new LinkedHashMap<>();
        Map<Pair,Map<Series,Double>> all=new LinkedHashMap<>();
        for(var v:rows("lags.csv")){
            Series s=new Series(v);
            int lag=Integer.parseInt(v[2]),b=Integer.parseInt(v[3]);
            long w=Long.parseLong(v[4]);
            Counts z=new Counts(v,4*w*n[min(b,4)]);
            if(b==5){peak.put(s,z);continue;}
            if(w!=25000L*(s.r-1-lag))throw new IllegalStateException();
            tab.put(new Cell(s,lag,b),z);
        }
        if(tab.size()!=24*25||peak.size()!=24)throw new IllegalStateException("Need 24 complete series.");
        for(var v:rows("pairs.csv.gz")){
            Series s=new Series(v);Pair p=new Pair(Integer.parseInt(v[2]),Integer.parseInt(v[3]));
            Counts z=new Counts(v,100000L*(s.r-2));
            check.merge(new Cell(s,1,p.band()),z,Counts::plus);
            all.computeIfAbsent(p,k->new LinkedHashMap<>()).put(s,z.ppm());
            if(p.selected())special.put(s,z);
            else if(p.d2()==72)sameRadius.merge(s,z,Counts::plus);
        }
        if(check.size()!=120||special.size()!=24||all.size()!=1128)throw new IllegalStateException();
        check.forEach((k,z)->{if(!z.equals(tab.get(k)))throw new IllegalStateException("Pair check "+k);});
        Map<Series,Counts> blocks=new LinkedHashMap<>();
        Map<Series,List<Double>> bv=new LinkedHashMap<>();
        for(var v:rows("blocks.csv")){
            Series s=new Series(v);Counts z=new Counts(v,4*n[4]*Long.parseLong(v[3]));
            blocks.merge(s,z,Counts::plus);bv.computeIfAbsent(s,k->new ArrayList<>()).add(z.ppm());
        }
        try(var raw=writer("series",HEAD);var pick=writer("special",HEAD);
            var sums=writer("summary","set,lag,band,group,n,positive,level_pct,ppm,se,lo,hi,omit_min,omit_max");
            var rates=writer("rates","set,lag,band,same_ppm,shifted_ppm,crossSame_ppm,crossShifted_ppm,contrast_ppm");
            var detail=writer("controls","basis,rounds,far_ppm,block_se,excluding_selected,other_equal_radius,peak_fraction,peak_contribution_ppm,quiet_contribution_ppm");
            var ranks=writer("pairs","i,j,xi,yi,xj,yj,distance2,long_ppm,long_se,repeat_ppm,repeat_se")){
            tab.forEach((k,z)->z.row(raw,k.s,k.lag,BANDS[k.band],n[k.band]));
            special.forEach((s,z)->z.row(pick,s,1,"selected",1));
            for(Series s:peak.keySet()){
                Counts z=tab.get(new Cell(s,1,4)),p=peak.get(s),a=special.get(s);
                if(!z.equals(blocks.get(s))||bv.get(s).size()!=100)throw new IllegalStateException("Block check");
                double frac=(double)p.denom/z.denom;
                detail.printf("%s,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f%n",s.csv(),z.ppm(),
                    sem(bv.get(s).stream().mapToDouble(d->d).toArray()),z.minus(a).ppm(),sameRadius.get(s).ppm(),frac,
                    p.ppm()*frac,z.minus(p).ppm()*(1-frac));
            }
            for(String set:List.of("long","repeat")){
                boolean rep=set.equals("repeat");
                for(int lag:List.of(1,2,4,8,16))for(int b=0;b<5;b++){
                    Map<Series,Double> g=new LinkedHashMap<>();double[] u=new double[4];
                    for(Series s:peak.keySet())if(s.set().equals(set)){
                        Counts z=tab.get(new Cell(s,lag,b));g.put(s,z.ppm());
                        long[] fields={z.a,z.b,z.c,z.d};
                        for(int i=0;i<4;i++)u[i]+=1e6*fields[i]/z.denom;
                    }
                    String id=set+","+lag+","+BANDS[b];
                    if(lag==1&&b==4)details(sums,id,g,rep);
                    else describe(sums,id+",all",g.values(),false);
                    rates.printf("%s,%.10f,%.10f,%.10f,%.10f,%.10f%n",id,u[0]/g.size(),u[1]/g.size(),u[2]/g.size(),u[3]/g.size(),
                        (u[0]-u[1]-u[2]+u[3])/g.size());
                }
                for(String name:List.of("selected","others","same_radius")){
                    Map<Series,Double> g=new LinkedHashMap<>();
                    for(Series s:peak.keySet())if(s.set().equals(set)){
                        Counts z=switch(name){
                            case "others"->tab.get(new Cell(s,1,4)).minus(special.get(s));
                            case "same_radius"->sameRadius.get(s);
                            default->special.get(s);
                        };
                        g.put(s,z.ppm());
                    }
                    details(sums,set+",1,"+name,g,rep&&name.equals("selected"));
                }
            }
            for(Pair p:pairs){
                var g=all.get(p);
                if(g.size()!=24)throw new IllegalStateException();
                ranks.printf("%d,%d,%d,%d,%d,%d,%d",p.i,p.j,x[p.i],y[p.i],x[p.j],y[p.j],p.d2());
                for(String set:List.of("long","repeat")){
                    double[] a=g.entrySet().stream().filter(e->e.getKey().set().equals(set)).mapToDouble(Map.Entry::getValue).toArray();
                    ranks.printf(",%.10f,%.10f",mean(a),sem(a));
                }
                ranks.println();
            }
        }
    }
    public static void main(String[] args)throws Exception{Locale.setDefault(Locale.ROOT);run();}
}
