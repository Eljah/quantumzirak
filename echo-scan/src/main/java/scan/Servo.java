package scan;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Compare source and plotted rows. Same WLS and sign bootstrap as echo-ramsey/Headers. */
public final class Servo {
    private static final int DAY=86400, T0=1643241600, B=9999;
    private static final long SEED=210172L;
    private static final double STAR=86164.0905;
    private record Run(long time,int bright,int count,int nominal,double e3,boolean plotted) {
        int day() {return (int)((time-T0)/DAY);}
        boolean gap() {return time>=1644026496L && time<=1644065224L;}
        boolean complete() {return Double.isFinite(e3);}
        int stage() {
            if(!complete())return 1;
            if(5*count<=nominal)return 2;
            if(e3<=.20)return 3;
            if(e3>=.65)return 4;
            if(gap())return 5;
            return 6;
        }
    }
    private static double dot(double[] x,double[] y){
        double sum=0;
        for (int i=0;i<x.length;i++) sum+=x[i]*y[i];
        return sum;
    }
    private static double sumSq(double[] a) {return dot(a,a);}
    private static void axpy(double[] y,double s,double[] x) {
        for (int i=0;i<y.length;i++) y[i]+=s*x[i];
    }
    private static double[] solve(double[][] r,double[] z) {
        double[] b=z.clone();
        for(int j=b.length-1;j>=0;j--) {
            for(int k=j+1;k<b.length;k++) b[j]-=r[j][k]*b[k];
            b[j]/=r[j][j];
        }
        return b;
    }
    // Each test column is orthogonal to the entire restricted design.
    // Hence these four scores suffice for the exact refit RSS difference.
    private static void bootstrap(double[] y0, double[][] q,
                                  List<Run> a, double rss0, double obs, PrintWriter out) {
        Map<Integer,double[]> blocks=new TreeMap<>();
        for(int i=0;i<a.size();i++){
            double[] s=blocks.computeIfAbsent(a.get(i).day(),k->new double[4]);
            for(int j=0;j<4;j++) s[j]+=y0[i]*q[q.length-4+j][i];
        }
        Random random=new Random(SEED);
        int hits=0;
        for(int b=0;b<B;b++){
            double[] z=new double[4];
            for(double[] s:blocks.values()) axpy(z,random.nextBoolean()?1:-1,s);
            if(sumSq(z)>=obs-1e-10) hits++;
        }
        out.printf(Locale.ROOT,",%d,%.12f,%.12f,%.12f,%d,%d,%.4f%n",blocks.size(),rss0,rss0-obs,obs,B,hits,(1.+hits)/(1+B));
    }

    private static double[] fit(List<Run> a,String tag,boolean control,PrintWriter out){
        int n=a.size(),shift=control?1:0,p=16+shift,last=a.get(n-1).day()+1;
        double[] y=new double[n],wt=new double[last];
        double[][] q=new double[p][n],r=new double[p][p];
        for(int i=0;i<n;i++){
            Run x=a.get(i);
            wt[x.day()]+=x.count;
            y[i]=(double)x.bright/x.count;
            if(control)q[0][i]=x.e3;
            for(int j=0;j<16;j+=2) {
                double arg=(1+(j%8)/2)*(2*Math.PI)*((x.time-T0)/(j<8?(double)DAY:STAR));
                q[shift+j][i]=StrictMath.cos(arg);
                q[shift+j+1][i]=StrictMath.sin(arg);
            }
        }
        for(int j=-1;j<p;j++) {
            double[] v=j<0?y:q[j],byDate=new double[last];
            for(int i=0;i<n;i++)byDate[a.get(i).day()]+=a.get(i).count*v[i];
            for(int i=0;i<n;i++){
                Run u=a.get(i);
                v[i]=(v[i]-byDate[u.day()]/wt[u.day()])*Math.sqrt(u.count);
            }
        }
        double[] z=new double[p];
        double[] y0=y.clone(), e=y.clone();
        // Modified Gram-Schmidt with a second orthogonalization pass.
        for(int j=0;j<p;j++) {
            for(int rep=0;rep<2;rep++) for(int k=0;k<j;k++){
                double x=dot(q[k],q[j]);
                r[k][j]+=x;
                axpy(q[j],-x,q[k]);
            }
            r[j][j]=Math.sqrt(sumSq(q[j]));
            if(!(r[j][j]>1e-7)) throw new IllegalStateException("rank");
            for(int i=0;i<n;i++)q[j][i]/=r[j][j];
            z[j]=dot(y,q[j]);
            if(j<p-4) axpy(y0,-z[j],q[j]);
            axpy(e,-z[j],q[j]);
        }
        double rss0=sumSq(y0), delta=sumSq(Arrays.copyOfRange(z,p-4,p));
        if(Math.abs(rss0-sumSq(e)-delta)>1e-8) throw new IllegalStateException("RSS");

        double[] b=solve(r,z);
        if(out==null)return b;
        out.printf(Locale.ROOT,"%s,%d,%d,%d",tag,a.size(),
                a.stream().mapToInt(Run::count).sum(),a.stream().mapToInt(Run::bright).sum());
        for(int j=p-4;j<p;j+=2)
            out.printf(Locale.ROOT,",%.12f,%.12f,%.12f",b[j],b[j+1],Math.hypot(b[j],b[j+1]));
        bootstrap(y0,q,a,rss0,delta,out);
        return b;
    }
    public static void run()throws Exception {
        List<Run> src=new ArrayList<>();
        var lines=Files.readAllLines(Path.of("data/servo.csv"));
        for(String line:lines.subList(1,lines.size())){
            String[] x=line.split(",",-1);
            Run r=new Run(Long.parseLong(x[0]),Integer.parseInt(x[1]),Integer.parseInt(x[2]),
                Integer.parseInt(x[3]),x[4].isEmpty()?Double.NaN:Double.parseDouble(x[4]),x[5].equals("1"));
            if(r.plotted!=(r.stage()==6) || r.count<=0 || r.bright>r.count || r.bright<0)
                throw new IllegalStateException("selection mismatch "+r.time);
            src.add(r);
        }
        if(src.size()!=11840 || src.stream().filter(Run::plotted).count()!=11068)
            throw new IllegalStateException("source length");
        Files.createDirectories(Path.of("results"));
        try(var jack=Study.out("servo_days","excluded_utc,sample,c3,s3,a3,c4,s4,a4")){
            for(int day:src.stream().mapToInt(Run::day).distinct().toArray()){
                var date=java.time.LocalDate.ofEpochDay(T0/DAY+day);
                for(boolean subset:new boolean[]{false,true}){
                    var keep=src.stream().filter(x->x.day()!=day&&(!subset||x.plotted)).toList();
                    double[] b=fit(keep,"",false,null);
                    jack.printf(Locale.ROOT,"%s,%s",date,subset?"plotted":"all");
                    for(int j=12;j<16;j+=2)jack.printf(Locale.ROOT,",%.12f,%.12f,%.12f",b[j],b[j+1],StrictMath.hypot(b[j],b[j+1]));
                    jack.println();
                }
            }
        }
        try(var out=new PrintWriter("results/servo_fit.csv");
            var cuts=new PrintWriter("results/servo_selection.csv")){
            out.println("sample,rows,cycles,bright,c3,s3,amp3,c4,s4,amp4,days,rss_null,rss_full,delta,draws,hits,p");
            cuts.println("group,rows,cycles,bright,bright_fraction");
            String[] labels={"all","complete","over_20pct","e3_above_20pct","in_band","plotted"};
            String[] groups={"missing_e3","few_cycles","low_e3","high_e3","interval_remaining","plotted"};
            for(int i=0;i<labels.length;i++){
                int stage=i+1;
                List<Run> sample=src.stream().filter(x->stage==6?x.plotted:x.stage()>=stage).toList();
                fit(sample,labels[i],false,out);
                summarize(src.stream().filter(x->x.stage()==stage).toList(),groups[i],cuts);
            }
            summarize(src.stream().filter(Run::gap).toList(),"whole_interval",cuts);
            summarize(src.stream().filter(r->!r.plotted).toList(),"all_omitted",cuts);
            fit(src.stream().filter(r->!r.gap()).toList(),"omit_interval_only",false,out);
            fit(src.stream().filter(Run::complete).toList(),"complete_adjust_e3",true,out);
            fit(src.stream().filter(Run::plotted).toList(),"plotted_adjust_e3",true,out);
        }
    }
    private static void summarize(List<Run> g,String name,PrintWriter out){
        int n=g.stream().mapToInt(Run::count).sum(), b=g.stream().mapToInt(Run::bright).sum();
        out.printf(Locale.ROOT,"%s,%d,%d,%d,%.10f%n",name,g.size(),n,b,b/(double)n);
    }
    public static void main(String[] args)throws Exception{run();}
}
