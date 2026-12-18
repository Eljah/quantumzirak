package delay;

import java.nio.file.*;
import java.util.*;
import java.io.*;

import delay.Geometry.Wave;
import delay.Archive.Epoch;
import static delay.Search.*;
import static delay.Archive.*;

public class Study {
    static final String PARAM="frame,index,beta,az_deg,dec_deg";
    static PrintWriter out(String name,String columns) throws IOException {
        var file=new PrintWriter("results/"+name+".csv");
        file.println(columns);
        return file;
    }
    static void test(PrintWriter tests,PrintWriter quantiles,String frame,String phase,
                     double score,double[] draws) {
        int hits=0;
        for (double x:draws) if(x>=score) hits++;
        Arrays.sort(draws);
        double p=(hits+1.)/(draws.length+1);
        tests.printf("%s,%s,%.12f,%d,%d,%.6f,%.12f,%.12f,%.12f%n",frame,phase,score,
                draws.length,hits,p,quantile(draws,.025),quantile(draws,.5),quantile(draws,.975));
        for(int i=0;i<=200;i++) quantiles.printf("%s,%s,%.3f,%.12f%n",frame,phase,i/200.,quantile(draws,i/200.));
    }
    static double quantile(double[] x,double f) {return x[Math.max(0,(int)Math.ceil(f*x.length)-1)];}

    static void score(PrintWriter out,List<Epoch> list,Wave w,String label,int m) {
        double[] x=pairScores(list,m,w);
        out.printf("%s,%s,%s,%d,%.12f,%.12f,%.12f,%.12f%n",CASES[m],w.params(),label,
                count(list),x[0],x[1],x[2],average(x));
    }
    static void path(PrintWriter out,List<Epoch> list,Wave w,String label) {
        for(Epoch e:list) {
            double[] lag=w.samples(e.center());
            double[] r=pairScores(List.of(e),0,w);
            out.printf("%s,%s,%s,%d,%d,%.9f,%.9f,%.9f,%.12f,%.12f,%.12f%n",
                       w.frame(),label,e.date(),e.center(),e.blocks(),lag[0]*1000/1024,
                       lag[1]*1000/1024,lag[2]*1000/1024,r[0],r[1],r[2]);
        }
    }
    static void profiles(PrintWriter out,List<Epoch> list,String label) {
        int blocks=count(list);
        for(int i=-60;i<=60;i++) {
            double[] sum=new double[3];
            for(Epoch e:list) for(int p=0;p<3;p++) sum[p]+=e.at(0,p,0,i)/blocks;
            out.printf("%s,%d,%.9f,%.12f,%.12f,%.12f%n",label,i,i*1000./1024,sum[0],sum[1],sum[2]);
        }
    }
    public static void main(String[] args) throws Exception {
        Locale.setDefault(Locale.ROOT);
        Geometry.check();
        boolean trainOnly=Arrays.equals(args,new String[]{"--train"});
        if(args.length>0 && !trainOnly) throw new IllegalArgumentException("expected --train or no arguments");
        Files.createDirectories(Path.of("results"));
        Wave[][] waves=new Wave[CASES.length][3];
        List<Epoch> train=read(false,false,false);
        try(var fit=out("fit","case,"+PARAM+",train_score");
            var map=out("map",PARAM+",train_score");
            var bySpeed=out("speed","case,"+PARAM+",train_score");
            var tests=out("selection","frame,split,score,reps,hits,p,p025,p500,p975");
            var q=out("discovery_quantiles","frame,split,fraction,score")) {
            for(int f=0;f<2;f++) {
                var which=f==0?"sky":"earth";
                Search s=new Search(train,which);
                for(int m=0;m<CASES.length;m++) {
                    Winner selected=s.winner(m,bySpeed,map);
                    waves[m][f]=selected.wave();
                    waves[m][2]=Wave.zero();
                    fit.printf("%s,%s,%.12f%n",CASES[m],selected.wave().params(),selected.value());
                    double independent=average(pairScores(train,m,selected.wave()));
                    if(Math.abs(selected.value()-independent)>1e-12) throw new AssertionError();
                    if(m==0) test(tests,q,which,"train",independent,s.maxima(1999));
                }
            }
        }
        if(trainOnly) return;
        // Holdout is opened only after verifying the complete training selection.
        if(Files.mismatch(Path.of("results/fit.csv"),Path.of("data/frozen.csv"))!=-1)
            throw new IllegalStateException("Different selection on training data");
        var hold=read(true,false,false);
        try(var scores=out("scores","case,"+PARAM+",split,blocks,hl,hv,lv,score");
            var details=out("prediction","frame,split,date,mid_gps,blocks,hl_ms,hv_ms,lv_ms,hl,hv,lv");
            var tests=out("transfer","frame,split,score,reps,hits,p,p025,p500,p975");
            var q=out("transfer_quantiles","frame,split,fraction,score");
            var instant=out("lags","split,sample,ms,hl,hv,lv");
            var masks=out("fixed_mask","case,"+PARAM+",split,blocks,hl,hv,lv,score")) {
            for (Wave w:waves[0]) {
                test(tests,q,w.frame(),"test",average(pairScores(hold,0,w)),fixedNull(hold,w,19999,2802001));
                path(details,train,w,"train");
                path(details,hold,w,"test");
            }
            for (boolean test:new boolean[]{false,true}) {
                List<Epoch> list=test?hold:train;
                String label=test?"test":"train";
                profiles(instant,list,label);
                for(int m=0;m<CASES.length;m++) for(Wave w:waves[m]) {
                    score(scores,list,w,label,m);
                    for (String day:list.stream().map(Epoch::date).distinct().toList())
                        score(scores,list.stream().filter(e->e.date().equals(day)).toList(),w,day,m);
                }
                for(int m=0;m<3;m++) for(Wave w:waves[0]) score(masks,list,w,label,m);
            }
        }

        recheck(waves[0],false);
        recheck(waves[0],true);
    }

    static void recheck(Wave[] fixed,boolean repeat) throws Exception {
        // No call to the search routine here. Read only fixed predictions.
        List<Epoch> later=read(true,true,repeat);
        String file=repeat?"repeat":"recheck", split=repeat?"repeat":"fresh";
        var dates=repeat?List.of(split,"2019-04-07","2019-04-08"):List.of(split,"2019-04-05","2019-04-06");
        if(fixed[1].index()!=1760 || fixed[1].beta()!=.5) throw new IllegalStateException("Earth vector");
        try(var scores=out(file,"mask,"+PARAM+",split,blocks,hl,hv,lv,score");
            var tests=out(file+"_test","frame,split,score,reps,hits,p,p025,p500,p975");
            var q=out(file+"_quantiles","frame,split,fraction,score")) {
            Wave primary=fixed[1];
            test(tests,q,primary.frame(),split,average(pairScores(later,0,primary)),
                    fixedNull(later,primary,19999,repeat?2804001:2803001));
            for(int mode=0;mode<2;mode++) for(Wave w:(repeat?new Wave[]{primary}:fixed)) {
                for(String period:dates) {
                    List<Epoch> part=later.stream().filter(e->period.equals(split) ||
                            period.equals(e.date())).toList();
                    if(part.isEmpty()) continue;
                    double[] x=pairScores(part,mode,w);
                    scores.printf("%s,%s,%s,%d,%.12f,%.12f,%.12f,%.12f%n",
                            mode==0?"wide":"main",w.params(),period,count(part),x[0],x[1],x[2],average(x));
                }
            }
        }
    }
}
