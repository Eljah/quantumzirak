package ramsey;

import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Locale;
import java.util.function.ToDoubleFunction;

/** Count balance, partial identification and selection sensitivity for the Yb-172 data. */
public final class Selection {
    private static final long T0 = 1643241600L;
    private static final int DAYS = 39;
    private record Run(int t, int b, int n, String id, int m, int hot, int exc, int q) {
        int day() { return t / 86400; }
        int remainder() { return m - n - exc - q; }
        boolean issues() { return id.startsWith("20220203") || id.startsWith("20220204"); }
        double[] waves(boolean drift) {
            double[] z = new double[drift ? 24 : 16];
            for (int j=0;j<8;j++) {
                double a = 2 * Math.PI * (j%4+1) * (t/(j<4 ? 86400.0 : 86164.0905));
                z[2*j] = StrictMath.cos(a);
                z[2*j+1] = StrictMath.sin(a);
            }
            if (drift) for(int j=0;j<8;j++) z[j+16] = z[j]*(t/86400.0-19)/19;
            return z;
        }
    }
    private static Run[] read() throws Exception {
        var ion = Files.readAllLines(Path.of("data/ion_runs.csv"));
        var aux = Files.readAllLines(Path.of("data/selection.csv"));
        check(ion.size()==11999 && ion.size()==aux.size());
        Run[] data = new Run[ion.size()-1];
        for(int k=0;k<data.length;k++) {
            String[] s=ion.get(k+1).split(","), f=aux.get(k+1).split(",");
            check(s[0].equals(f[0]));
            Run r=data[k]=new Run((int)(Long.parseLong(f[0])-T0),Integer.parseInt(s[1]),Integer.parseInt(s[2]),
                    s[3],s[3].equals("20220127-02")?20:50,Integer.parseInt(f[1]),
                    Integer.parseInt(f[2]),Integer.parseInt(f[3]));
            check(0<=r.b && r.b<=r.n && r.remainder()>=0 && r.hot>=r.remainder() && r.q>=0 && r.exc>=0);
        }
        return data;
    }
    private static void check(boolean v) { if (!v) throw new IllegalStateException("Selection consistency"); }
    private static double dot(double[] a,double[] b) {
        double s=0;
        for(int i=0;i<a.length;i++) s+=a[i]*b[i];
        return s;
    }
    // L maps unnormalized counts to the two fourth-harmonic coefficients. WLS fits fractions.
    private static double[][] operator(Run[] data,ToDoubleFunction<Run> weight,boolean drift) {
        int p=drift?24:16, n=data.length;
        double[][] xs=new double[n][], means=new double[DAYS][p];
        double[] wt=new double[DAYS];
        for(int i=0;i<n;i++) {
            Run v=data[i];
            double w=weight.applyAsDouble(v);
            xs[i]=v.waves(drift);
            wt[v.day()]+=w;
            for(int j=0;j<p;j++) means[v.day()][j]+=w*xs[i][j];
        }
        double[][] q=new double[p][n], upper=new double[p][p];
        double[] root=new double[n];
        for (int i=0;i<n;i++) {
            Run v=data[i];
            root[i]=Math.sqrt(weight.applyAsDouble(v));
            if (root[i]==0) continue;
            for(int j=0;j<p;j++) q[j][i]=root[i]*(xs[i][j]-means[v.day()][j]/wt[v.day()]);
        }
        for(int j=0;j<p;j++) {
            for (int pass=0;pass<2;pass++) for(int a=0;a<j;a++) {
                double c=dot(q[a],q[j]);
                upper[a][j]+=c;
                for(int i=0;i<n;i++) q[j][i]-=c*q[a][i];
            }
            double norm=upper[j][j]=Math.sqrt(dot(q[j],q[j]));
            check(norm>1e-7);
            for(int i=0;i<n;i++) q[j][i]/=norm;
        }
        var l=new double[2][n];
        for(int j=0;j<2;j++) {
            // Solve R^T a = selector. The response in QR coordinates is the count / sqrt(weight).
            double[] a=new double[p];
            for(int k=0;k<p;k++){
                a[k]=k==j+14?1:0;
                for(int b=0;b<k;b++)a[k]-=upper[b][k]*a[b];
                a[k]/=upper[k][k];
            }
            for(int i=0;i<n;i++)if(root[i]>0) {
                for(int k=0;k<p;k++) l[j][i]+=a[k]*q[k][i];
                l[j][i]/=root[i];
            }
        }
        return l;
    }
    private static double[] apply(double[][] l, Run[] rows, ToDoubleFunction<Run> count) {
        double[] v = Arrays.stream(rows).mapToDouble(count).toArray();
        return new double[]{dot(l[0],v),dot(l[1],v)};
    }
    private static void balance(Run[] d) throws Exception {
        try(var out=new PrintWriter("results/selection_counts.csv")){
            out.println("group,rows,nominal,bright,dark,no_exc,quench,remainder,hot,nonadditive,zero_valid,max_hot");
            for(String group:new String[]{"all","through_Feb02","Feb03_04","after_Feb04"}){
                int[] a=new int[10];
                int max=0;
                for(Run v:d){
                    String batch=v.issues()?"Feb03_04":v.id.compareTo("20220203")<0?"through_Feb02":"after_Feb04";
                    if(!group.equals("all")&&!batch.equals(group))continue;
                    int[] b={1,v.m,v.b,v.n-v.b,v.exc,v.q,v.remainder(),v.hot,v.hot==v.remainder()?0:1,v.n==0?1:0};
                    for(int i=0;i<a.length;i++)a[i]+=b[i];
                    max=Math.max(max,v.hot);
                }
                out.print(group);
                for(int x:a)out.print(","+x);
                out.println(","+max);
            }
        }
    }
    private static void channel(PrintWriter out,String name,double[][] op,Run[] data,ToDoubleFunction<Run> f){
        double[] b=apply(op,data,f);
        out.printf(Locale.ROOT,"%s,%.12f,%.12f,%.12f%n",name,b[0],b[1],Math.hypot(b[0],b[1]));
    }
    private static void channels(Run[] data) throws Exception {
        double[][] op=operator(data,r->r.m,false);
        try(var out=new PrintWriter("results/selection_channels.csv")){
            out.println("per_nominal,c4,s4,amplitude");
            channel(out,"bright",op,data,r->r.b);
            channel(out,"dark",op,data,r->r.n-r.b);
            channel(out,"no_exc",op,data,r->r.exc);
            channel(out,"quench",op,data,r->r.q);
            channel(out,"remainder",op,data,Run::remainder);
            channel(out,"valid",op,data,r->r.n);
            channel(out,"hot",op,data,r->r.hot);
        }
    }
    private static void bounds(Run[] data) throws Exception {
        try(var out=new PrintWriter("results/selection_bounds.csv")){
            out.println("scheme,rows,valid,quench,c4,s4,amplitude,c_min,c_max,s_min,s_max");
            for(String name:new String[]{"all","omit_Feb03_04","hot_zero","no_quench","solar_drift"}){
                Run[] v=Arrays.stream(data).filter(r->switch(name) {
                    case "omit_Feb03_04" -> !r.issues();
                    case "hot_zero" -> r.hot==0;
                    case "no_quench" -> r.q==0;
                    default -> true;
                }).toArray(Run[]::new);
                boolean drift=name.equals("solar_drift");
                double[] b=apply(operator(v,r->r.n,drift),v,r->r.b);
                out.printf(Locale.ROOT,"%s,%d,%d,%d,%.12f,%.12f,%.12f",name,v.length,
                    Arrays.stream(v).mapToInt(r->r.n).sum(),Arrays.stream(v).mapToInt(r->r.q).sum(),
                    b[0],b[1],Math.hypot(b[0],b[1]));
                double[][] l=operator(v,r->r.n+r.q,drift);
                double[] start=apply(l,v,r->r.b);
                for(int j=0;j<2;j++){
                    double low=start[j],high=start[j];
                    for(int i=0;i<v.length;i++){
                        double step=l[j][i]*v[i].q;
                        if(step<0)low+=step;else high+=step;
                    }
                    out.printf(Locale.ROOT,",%.12f,%.12f",low,high);
                }
                out.println();
            }
        }
    }
    private static void demonstration(Run[] d) throws Exception {
        double[][] op=operator(d,r->r.n,false);
        double[] b=apply(op,d,r->r.b);
        try(var out=new PrintWriter("results/selection_demo.csv")){
            out.println("baseline,min_relative_odds,max_relative_odds,max_pass_1,max_pass_0,recovered_c4,recovered_s4");
            for(boolean daily:new boolean[]{false,true}) {
                double[] num=new double[DAYS],den=new double[DAYS];
                for(Run v:d){int k=daily?v.day():0;num[k]+=v.b;den[k]+=v.n;}
                double[] synthetic=new double[d.length];
                double lo=Double.POSITIVE_INFINITY,hi=0,max1=0,max0=0;
                for(int i=0;i<d.length;i++){
                    Run v=d[i]; if(v.n==0) continue;
                    int k=daily?v.day():0;
                    double p=num[k]/den[k],s=(double)v.n/v.m;
                    double[] x=v.waves(false);
                    double target=p+x[14]*b[0]+x[15]*b[1];
                    double a=s*target/p,c=s*(1-target)/(1-p);
                    check(a>=0 && a<=1 && c>=0 && c<=1 && Math.abs(a*p+c*(1-p)-s)<1e-12);
                    lo=Math.min(lo,a/c);hi=Math.max(hi,a/c);
                    max1=Math.max(max1,a);max0=Math.max(max0,c);
                    synthetic[i]=v.m*a*p;
                }
                double c4=dot(op[0],synthetic),s4=dot(op[1],synthetic);
                check(Math.abs(c4-b[0])<1e-10 && Math.abs(s4-b[1])<1e-10);
                out.printf(Locale.ROOT,"%s,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f%n",
                    daily?"daily":"global",lo,hi,max1,max0,c4,s4);
            }
        }
    }
    public static void run() throws Exception {
        Run[] data=read();
        balance(data);channels(data);bounds(data);demonstration(data);
    }
    public static void main(String[] args) throws Exception {run();}
}
