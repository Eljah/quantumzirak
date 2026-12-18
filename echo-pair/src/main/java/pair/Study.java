package pair;

import java.io.*;
import java.nio.file.*;
import java.time.*;
import java.util.*;
import java.util.function.Predicate;
import static pair.Archive.*;

public final class Study {
    static final Path OUT=Path.of("results");
    static final String[] NAMES={"lag","zero","reverse","narrow","low","high","cw"};
    static final int REPS=99_999;
    static PrintWriter csv(String name,String header) throws IOException {
        var w=new PrintWriter(Files.newBufferedWriter(OUT.resolve(name+".csv")));
        w.println(header);
        return w;
    }
    static String date(int gps) {
        return Instant.ofEpochSecond(gps+315964782L).atOffset(ZoneOffset.UTC).toLocalDate().toString();
    }
    static String num(double x) {return Double.isFinite(x)?String.format(Locale.ROOT,"%.12f",x):"";}
    static double[] scores(List<Block> blocks) {
        double[] s=new double[NAMES.length];
        for (var b:blocks) for (int j=0;j<s.length;j++) s[j]+=b.scores()[j];
        for (int j=0;j<s.length;j++) s[j]/=blocks.size();
        return s;
    }
    // Jackknife over observing dates. Intervals assume approximately independent dates.
    static double jackknife(List<Block> blocks) {
        var byDay=new TreeMap<String,double[]>();
        double total=0;
        for (var b:blocks) {
            double[] s=byDay.computeIfAbsent(date(b.file()),k->new double[2]);
            s[0]+=b.scores()[0];s[1]++;total+=b.scores()[0];
        }
        int k=byDay.size();
        if (k<2) return Double.NaN;
        double m=0;
        for (double[] s:byDay.values()) {
            s[0]=(total-s[0])/(blocks.size()-s[1]);
            m+=s[0]/k;
        }
        double ss=0;
        for (double[] s:byDay.values()) ss+=(s[0]-m)*(s[0]-m);
        return Math.sqrt((k-1.0)/k*ss);
    }
    static void group(PrintWriter w,String group,String name,List<Block> all,Predicate<Block> accept) {
        var blocks=all.stream().filter(accept).toList();
        if (blocks.isEmpty()) throw new IllegalArgumentException(name);
        long dates=blocks.stream().map(b->date(b.file())).distinct().count();
        var line=new StringJoiner(",");
        line.add(group).add(name).add(""+dates).add(""+blocks.size()).add(""+(blocks.size()*30));
        for (double v:scores(blocks)) line.add(num(v));
        double se=jackknife(blocks);
        line.add(num(se));
        w.println(line);
    }

    static void tables(Archive a,Archive old) throws IOException {
        var header="group,name,days,blocks,seconds,"+String.join(",",NAMES)+",day_jackknife_se";
        try (var w=csv("groups",header);var d=csv("dates",header);var leave=csv("omit",header);
             var ref=csv("history",header)) {
            group(w,"primary","all",a.blocks,b->true);
            for (String run:List.of("O2","O3a","O3b","O4a"))
                group(w,"run",run,a.blocks,b->b.run().equals(run));
            group(w,"control","outside_O3a",a.blocks,b->!b.run().equals("O3a"));
            for (String month:a.blocks.stream().map(Block::month).distinct().toList()) {
                group(w,"month",month,a.blocks,b->b.month().equals(month));
                group(leave,"omit",month,a.blocks,b->!b.month().equals(month));
            }
            for (int file:a.blocks.stream().map(Block::file).distinct().toList())
                group(d,"date",date(file),a.blocks,b->b.file()==file);
            for (String day:old.blocks.stream().map(b->date(b.file())).distinct().toList())
                group(ref,"history",day,old.blocks,b->date(b.file()).equals(day));
            group(ref,"history","april05_06",old.blocks,b->date(b.file()).compareTo("2019-04-07")<0);
            group(ref,"history","april07_08",old.blocks,b->date(b.file()).compareTo("2019-04-07")>=0);
            group(ref,"history","april05_08",old.blocks,b->true);
        }
    }
    static double[] contrasts(double[] three) {
        return new double[]{three[0],three[0]-three[1],three[0]-three[2]};
    }
    static double[] test(Archive a,boolean whole,PrintWriter w) {
        var chunks=new TreeMap<Integer,double[]>();
        int duration=whole?4096:256;
        for (Epoch e:a.epochs) {
            double[] v=chunks.computeIfAbsent(e.gps()/duration,k->new double[90]);
            for (int i=0;i<v.length;i++) v[i]+=e.values()[i];
        }
        double[][] vals=chunks.values().toArray(double[][]::new);
        double[] seen=new double[3];
        for (double[] v:vals) for(int i=0;i<3;i++) seen[i]+=v[i];
        double[] obs=contrasts(seen);
        int n=a.blocks.size();
        for (int i=0;i<3;i++) obs[i]/=n;
        var rng=new SplittableRandom(whole?291219:291218);
        double[][] sim=new double[3][REPS];
        for (int rep=0;rep<REPS;rep++) {
            double x=0,z=0,r=0;
            for (double[] v:vals) {
                int j=3*rng.nextInt(30);
                x+=v[j];z+=v[j+1];r+=v[j+2];
            }
            sim[0][rep]=x/n;
            sim[1][rep]=(x-z)/n;
            sim[2][rep]=(x-r)/n;
        }
        String[] names={"lag","lag_minus_zero","lag_minus_reverse"};
        double[] ps=new double[3];
        for (int i=0;i<3;i++) {
            var t=sim[i];
            int hits=0;
            double sum2=0;
            for (double v:t) {
                if(v>=obs[i]) hits++;
                sum2+=v*v;
            }
            Arrays.sort(t);
            ps[i]=(hits+1.)/(REPS+1);
            w.printf(Locale.ROOT,"%d,%d,%s,%d,%s,%d,%d,%.5f,%s,%s,%s,%s%n",duration,vals.length,
                names[i],n,num(obs[i]),REPS,hits,ps[i],num(t[2499]),num(t[49999]),num(t[97499]),num(Math.sqrt(sum2/REPS)));
        }
        return ps;
    }
    static void referenceNoise(Archive old) throws IOException {
        try (var w=csv("history_noise","dates,blocks,lag,slide_sd,lag_minus_zero,lag_minus_reverse")) {
            for (int day:new int[]{5,7}) {
                int n=0;
                double var=0;
                double[] obs=new double[3];
                for (var e:old.epochs) {
                    int d=LocalDate.parse(date(e.gps())).getDayOfMonth();
                    if (d<day || d>day+1) continue;
                    n+=e.count();
                    for (int j=0;j<3;j++) obs[j]+=e.values()[j];
                    for (int j=0;j<90;j+=3) var+=e.values()[j]*e.values()[j]/30;
                }
                double[] c=contrasts(obs);
                if (n!=(day==5?448:461) || Math.abs(c[0]/n-(day==5?.000668423151:.000692970693))>1e-10)
                    throw new IllegalStateException("Old result not reproduced");
                w.printf(Locale.ROOT,"%d-%d,%d,%s,%s,%s,%s%n",day,day+1,n,num(c[0]/n),
                         num(Math.sqrt(var)/n),num(c[1]/n),num(c[2]/n));
            }
        }
    }
    public static void main(String[] args) throws Exception {
        Files.createDirectories(OUT);
        var old=new Archive("april_");
        referenceNoise(old);
        if (args.length>0 && args[0].equals("--history")) return;
        var a=new Archive("");
        tables(a,old);
        try(var w=csv("tests","chunk_s,chunks,statistic,blocks,observed,draws,hits,p,null025,null500,null975,null_rms")) {
            double[] p=test(a,false,w);
            test(a,true,w);
            double m=scores(a.blocks)[0];
            boolean primary=m>0 && p[0]<=.05;
            boolean sign=primary;
            for (boolean o3a:new boolean[]{true,false})
                sign&=scores(a.blocks.stream().filter(b->b.run().equals("O3a")==o3a).toList())[0]>0;
            System.out.printf(Locale.ROOT,"N=%d S=%.12f p=%.5f primary=%s transfer=%s prefers_lag=%s%n",
                a.blocks.size(),m,p[0],primary,sign,primary&&p[1]<=.05&&p[2]<=.05);
        }
        Monitors.compare(a,old);
    }
}
