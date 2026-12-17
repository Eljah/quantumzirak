package ramsey;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Compare RF timings against the headers. WLS and sign bootstrap follow echo-sidere/Ion. */
public final class Headers {
    private static final int DAY=86400, T0=1643241600, B=9999;
    private static final long SEED=210172L;
    private static final double STAR=86164.0905;
    private record Run(long time,int bright,int count,String source,int run) {
        int day() {return (int)((time-T0)/DAY);}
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

    private record Header(String source,int n,double pi,double waitUs,double total,int intervals,double min,double med) {
        double block(){return 10*pi+20*waitUs;}
        double expected(){return n*block()+pi;}
        int inferred(){return total==0 ? -1 : (int)Math.round((total-pi)/block());}
        boolean ok(){return Math.abs(total-expected())<1e-6;}
        int averages(){return source.equals("20220127-02")?20:50;}
    }

    private static void fit(List<Run> a,String tag,PrintWriter out){
        int n=a.size(),p=16,last=a.get(n-1).day()+1;
        double[] y=new double[n],wt=new double[last];
        double[][] q=new double[p][n],r=new double[p][p];
        for(int i=0;i<n;i++){
            Run x=a.get(i);
            wt[x.day()]+=x.count;
            y[i]=(double)x.bright/x.count;
            for(int j=0;j<p;j+=2) {
                double arg=(1+(j%8)/2)*(2*Math.PI)*((x.time-T0)/(j<8?(double)DAY:STAR));
                q[j][i]=StrictMath.cos(arg);
                q[j+1][i]=StrictMath.sin(arg);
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
        out.printf(Locale.ROOT,"%s,%d,%d,%d,%d",tag,a.stream().map(Run::source).distinct().count(),a.size(),
                a.stream().mapToInt(Run::count).sum(),a.stream().mapToInt(Run::bright).sum());
        for(int j=12;j<p;j+=2)
            out.printf(Locale.ROOT,",%.12f,%.12f,%.12f",b[j],b[j+1],Math.hypot(b[j],b[j+1]));
        bootstrap(y0,q,a,rss0,delta,out);
    }
    private static void timing(Header h,List<Run> runs,PrintWriter out,List<Header> seq,int idx) {
        List<Integer> intervals=new ArrayList<>();
        for(int i=1;i<runs.size();i++){
            Run a=runs.get(i-1),b=runs.get(i);
            if(b.run==a.run+1)intervals.add((int)(b.time-a.time));
        }
        Collections.sort(intervals);
        int n=intervals.size();
        double median=(intervals.get((n-1)/2)+intervals.get(n/2))/2.;
        if(n!=h.intervals || Math.abs(h.min-intervals.get(0))>1 || Math.abs(h.med-median)>1
                || (h.total>0 && Math.abs(h.total-h.pi-h.block()*h.inferred())>1e-5))
            throw new IllegalStateException(h.source);
        String neighbours=",,";
        if(!h.ok()){
            int l=idx-1,u=idx+1;
            while(l>=0&&(!seq.get(l).ok()||seq.get(l).averages()!=h.averages()))l--;
            while(u<seq.size()&&(!seq.get(u).ok()||seq.get(u).averages()!=h.averages()))u++;
            Header left=seq.get(l),right=seq.get(u);
            neighbours=String.format(Locale.ROOT,"%s,%s,%.6f",left.source,right.source,h.med-.5*(left.med+right.med));
        }
        out.printf(Locale.ROOT,"%s,%d,%d,%d,%d,%d,%d,%.2f,%.2f,%s,%d,%.8f,%d,%.1f,%.4f,%.4f,%s%n",
            h.source,runs.get(0).time,runs.get(runs.size()-1).time,runs.size(),
            runs.stream().mapToInt(Run::count).sum(),h.averages(),h.n,h.expected(),h.total,
            h.inferred()<0?"":Integer.toString(h.inferred()),h.ok()?1:0,
            h.averages()*(h.total-h.expected())*1e-6,n,median,h.min,h.med,neighbours);
    }
    public static void run()throws Exception{
        Map<String,Header> headers=new HashMap<>();
        var meta=Files.readAllLines(Path.of("data/header.csv"));
        if(meta.size()!=78)throw new IllegalStateException("header count");
        for(String line:meta.subList(1,meta.size())){
            String[] c=line.split(",");
            Header h=new Header(c[0],Integer.parseInt(c[1]),Double.parseDouble(c[2]),
                    Double.parseDouble(c[3]),Double.parseDouble(c[4]),Integer.parseInt(c[5]),
                    Double.parseDouble(c[6]),Double.parseDouble(c[7]));
            if(headers.put(c[0],h)!=null)throw new IllegalStateException("duplicate header");
        }
        List<Run> usable=new ArrayList<>();
        Map<String,List<Run>> grouped=new LinkedHashMap<>();
        List<String> lines=Files.readAllLines(Path.of("data/ion_runs.csv"));
        for(String line:lines.subList(1,lines.size())){
            String[] v=line.split(",");
            Run x=new Run(Long.parseLong(v[0]),Integer.parseInt(v[1]),Integer.parseInt(v[2]),v[3],Integer.parseInt(v[4]));
            grouped.computeIfAbsent(x.source,k->new ArrayList<>()).add(x);
            if(x.count>0)usable.add(x);
        }
        if(!headers.keySet().equals(grouped.keySet()) || grouped.get("20220203_01-01").size()!=21
                || headers.values().stream().filter(Header::ok).count()!=66 || usable.size()!=11840)
            throw new IllegalStateException("source alignment");
        Files.createDirectories(Path.of("results"));
        try(var out=new PrintWriter("results/header_timing.csv")){
            out.println("source,start_unix_s,end_unix_s,rows,cycles,nominal_per_row,n_rep,computed_us,t_RFtotal_us,implied_n,match,predicted_change_s,intervals,utc_median_s,rel_min_s,rel_median_s,prev_matched,next_matched,observed_change_s");
            var seq=grouped.keySet().stream().map(headers::get).toList();
            for(int i=0;i<seq.size();i++)timing(seq.get(i),grouped.get(seq.get(i).source),out,seq,i);
        }
        try(var out=new PrintWriter("results/header_fit.csv")){
            out.println("sample,files,rows,cycles,bright,c3,s3,amp3,c4,s4,amp4,days,rss_null,rss_full,delta,draws,hits,p");
            fit(usable,"all",out);
            fit(usable.stream().filter(x->headers.get(x.source).ok()).toList(),"matched",out);
            fit(usable.stream().filter(x->headers.get(x.source).total>0).toList(),"omit_zero",out);
            fit(usable.stream().filter(x->{Header h=headers.get(x.source);return h.ok()||h.total==0;}).toList(),"omit_short",out);
        }
    }
    public static void main(String[] args)throws Exception{run();}
}
