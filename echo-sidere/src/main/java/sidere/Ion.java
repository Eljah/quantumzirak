package sidere;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Bright fractions in 172Yb+. Conditional WLS with UTC-date fixed effects. */
public final class Ion {
    private static final int DAY=86400, T0=1643241600, B=9999;
    private static final long SEED=210172L;
    private static final double STAR=86164.0905;
    private record Run(long time,int bright,int count,String source) {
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
    private static void bootstrap(String tag, int days, double[] y0, double[][] q,
                                  List<Run> a, double rss0, double obs, PrintWriter out) {
        Map<Integer,double[]> blocks=new TreeMap<>();
        for(int i=0;i<a.size();i++){
            double[] s=blocks.computeIfAbsent(a.get(i).day()/days,k->new double[4]);
            for(int j=0;j<4;j++) s[j]+=y0[i]*q[q.length-4+j][i];
        }
        Random random=new Random(SEED);
        int hits=0;
        double[] stats=new double[B];
        for(int b=0;b<B;b++){
            double[] z=new double[4];
            for(double[] s:blocks.values()) axpy(z,random.nextBoolean()?1:-1,s);
            stats[b]=sumSq(z);
            if(stats[b]>=obs-1e-10) hits++;
        }
        Arrays.sort(stats);
        out.printf(Locale.ROOT,"%s,%d,%d,%d,%.12f,%.12f,%.12f,%.12f,%d,%d,%.4f%n",
                tag,a.size(),days,blocks.size(),rss0,rss0-obs,obs,stats[9499],B,hits,(hits+1.)/(B+1));
    }
    // Exhaust all distinct signs up to simultaneous sign flip. No Monte Carlo adjustment here.
    private static void exactSignFlip(double[] y0,double[][] q,List<Run> a,double obs) throws IOException {
        try(PrintWriter out=new PrintWriter(Files.newBufferedWriter(Path.of("results/ion_offsets.csv")))){
            out.println("block_days,offset_days,blocks,patterns,hits,p");
            for(int days=2;days<=3;days++) for(int shift=0;shift<days;shift++){
                Map<Integer,double[]> blocks=new TreeMap<>();
                for(int i=0;i<a.size();i++){
                    int key=Math.floorDiv(a.get(i).day()-shift,days);
                    double[] s=blocks.computeIfAbsent(key,k->new double[4]);
                    for(int j=0;j<4;j++) s[j]+=y0[i]*q[q.length-4+j][i];
                }
                double[][] rows=blocks.values().toArray(double[][]::new);
                int patterns=1<<(rows.length-1),hits=0;
                double[] z=new double[4];
                for(int mask=0;mask<patterns;mask++){
                    System.arraycopy(rows[0],0,z,0,4);
                    for(int j=1;j<rows.length;j++) axpy(z,((mask>>(j-1))&1)==0 ? 1:-1,rows[j]);
                    if(sumSq(z)>=obs-1e-10) hits++;
                }
                out.printf(Locale.ROOT,"%d,%d,%d,%d,%d,%.12f%n",days,shift,rows.length,patterns,hits,hits/(double)patterns);
            }
        }
    }
    private static void fit(List<Run> a,String tag,boolean solar,boolean solarDrift,
                            PrintWriter test, PrintWriter fit, PrintWriter totals) throws IOException {
        int n=a.size(),p=(solar?16:8)+(solarDrift?8:0);
        int last=a.get(n-1).day()+1;
        double[] y=new double[n], w=new double[n], wt=new double[last];
        double[][] q=new double[p][n], r=new double[p][p];
        int[] num=new int[last], count=new int[last], bright=new int[last];
        for(int i=0;i<n;i++) {
            Run x=a.get(i);
            w[i]=Math.sqrt(x.count);
            y[i]=(double)x.bright/x.count;
            int id=x.day();
            num[id]++;
            wt[id]+=x.count;
            count[id]+=x.count;
            bright[id]+=x.bright;
            for(int j=0;j<p;j+=2) {
                double t=x.time-T0;
                double arg=(1+(j%8)/2)*(2*Math.PI)*(t/(j<p-8?DAY:STAR));
                double scale=(solarDrift && j>=8 && j<16)?(t/DAY-19)/19:1;
                q[j][i]=StrictMath.cos(arg)*scale;
                q[j+1][i]=StrictMath.sin(arg)*scale;
            }
        }
        if(tag.equals("main")) for(int d=0;d<last;d++) if(count[d]>0)
            totals.printf(Locale.ROOT,"%s,%d,%d,%d,%.10f%n",
                    java.time.LocalDate.ofEpochDay(T0/DAY+d),num[d],count[d],bright[d],(double)bright[d]/count[d]);
        double[] time=new double[n],centers=new double[last],norm=new double[last];
        for(int i=0;i<n;i++) {
            Run x=a.get(i);
            time[i]=(double)((x.time-T0)%DAY)/DAY;
            centers[x.day()]+=time[i]*x.count;
        }
        for(int i=0;i<n;i++) {
            Run x=a.get(i);
            time[i]-=centers[x.day()]/wt[x.day()];
            norm[x.day()]+=time[i]*time[i]*x.count;
        }
        // Frisch-Waugh-Lovell residualization, including both y and X, then prewhiten.
        for(int j=-1;j<p;j++) {
            double[] x=(j<0)?y:q[j], byDate=new double[last];
            for(int i=0;i<n;i++) byDate[a.get(i).day()]+=a.get(i).count*x[i];
            double[] slope=new double[last];
            if(tag.equals("day_slope")) for(int i=0;i<n;i++)
                slope[a.get(i).day()]+=a.get(i).count*time[i]*x[i];
            for(int i=0;i<n;i++){
                int id=a.get(i).day();
                x[i]=(x[i]-byDate[id]/wt[id]-time[i]*slope[id]/norm[id])*w[i];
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
        double[] coeff=solve(r,z), var=new double[p];
        // CR0 day-cluster sandwich via score sums of the whitened residuals.
        double[][] dayScore=new double[last][p];
        for(int i=0;i<n;i++) for(int j=0;j<p;j++) dayScore[a.get(i).day()][j]+=e[i]*q[j][i];
        for(double[] row:dayScore){
            double[] g=solve(r,row);
            for(int j=0;j<p;j++) var[j]+=g[j]*g[j];
        }
        for(int j=0;j<p;j+=2)
            fit.printf(Locale.ROOT,"%s,%s,%d,%.12f,%.12f,%.12f,%.12f,%.12f%n",tag,
                j>=p-8?"sidereal":j>=8?"solar_trend":"solar",1+(j%8)/2,
                coeff[j],coeff[j+1],Math.hypot(coeff[j],coeff[j+1]),Math.sqrt(var[j]),Math.sqrt(var[j+1]));
        if(tag.equals("main")) exactSignFlip(y0,q,a,delta);
        int max=tag.equals("main")?3:1;
        for(int d=1;d<=max;d++) bootstrap(tag,d,y0,q,a,rss0,delta,test);
    }
    public static void run() throws Exception {
        List<Run> a=new ArrayList<>();
        List<String> lines=Files.readAllLines(Path.of("data/ion_runs.csv"));
        if(lines.size()!=11999) throw new IllegalStateException("rows");
        for(String line:lines.subList(1,lines.size())){
            String[] v=line.split(",");
            Run x=new Run(Long.parseLong(v[0]),Integer.parseInt(v[1]),Integer.parseInt(v[2]),v[3]);
            if(x.count>0) a.add(x);
        }
        if(a.size()!=11840 || a.stream().mapToInt(Run::count).sum()!=341141
                || a.stream().mapToInt(Run::bright).sum()!=143013) throw new IllegalStateException("input");
        Files.createDirectories(Path.of("results"));
        try(PrintWriter test=new PrintWriter(Files.newBufferedWriter(Path.of("results/ion_test.csv")));
            PrintWriter fit=new PrintWriter(Files.newBufferedWriter(Path.of("results/ion_fit.csv")));
            PrintWriter totals=new PrintWriter(Files.newBufferedWriter(Path.of("results/ion_days.csv")))) {
            test.println("case,rows,block_days,blocks,rss_null,rss_full,delta,boot_q95,B,hits,p");
            fit.println("case,period,m,cos,sin,amplitude,cr0_se_cos,cr0_se_sin");
            totals.println("utc_date,rows,valid,bright,fraction");
            fit(a,"main",true,false,test,fit,totals);
            fit(a,"day_slope",true,false,test,fit,totals);
            fit(a,"no_solar",false,false,test,fit,totals);
            fit(a,"drift",true,true,test,fit,totals);
            fit(a.stream().filter(x->!x.source.startsWith("20220203")&&!x.source.startsWith("20220204")).toList(),
                "omit_runs_feb3_4",true,false,test,fit,totals);
            fit(a.stream().filter(x->x.day()<19).toList(),"early",true,false,test,fit,totals);
            fit(a.stream().filter(x->x.day()>=19).toList(),"late",true,false,test,fit,totals);
        }
    }
    public static void main(String[] args) throws Exception {run();}
}
