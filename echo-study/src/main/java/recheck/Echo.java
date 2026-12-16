package recheck;

import java.nio.file.*;
import java.io.*;
import java.util.*;
import static java.lang.Math.*;

/** Reanalysis of published summaries and digitized plots. All CSV files use decimal points. */
public class Echo {
    static double[][] read(String name) throws IOException {
        try(var lines=Files.lines(Path.of("data",name+".csv"))) {
            return lines.skip(1).filter(s->!s.isBlank()).map(s->Arrays.stream(s.split(","))
                .mapToDouble(Double::parseDouble).toArray()).toArray(double[][]::new);
        }
    }
    static PrintWriter output(String name,String header) throws IOException {
        var w=new PrintWriter(Files.newBufferedWriter(Path.of("results",name+".csv")));
        w.println(header);
        return w;
    }
    static double sq(double x){return x*x;}
    record Fit(double a,double b,double xMean,double sumW,double ssx) {
        double estimate(double x){return exp(a+b*x);}
        double sigma(double x){return estimate(x)*sqrt(1/sumW+sq(x-xMean)/ssx);}
    }
    // WLS for log(y) = a + b * x. If sigma = 0, use unit weights (no uncertainty estimate).
    static Fit fit(double[][] rows, int n, int y, int sigma,boolean power){
        double s=0,sx=0,sy=0,sxx=0,sxy=0;
        for(int i=0;i<n;i++){
            var row=rows[i]; double x=power?log(row[0]):row[0],v=log(row[y]);
            double w=sigma==0?1:sq(row[y]/row[sigma]);
            s+=w; sx+=w*x; sy+=w*v; sxx+=w*x*x; sxy+=w*x*v;
        }
        double m=sx/s,ss=sxx-sx*m,b=(sxy-m*sy)/ss;
        return new Fit(sy/s-b*m,b,m,s,ss);
    }
    static void spins() throws IOException {
        var rows=read("spin_markers"); int n=rows.length;
        double[] ratios=new double[n];
        for(int i=0;i<n;i++){
            var r=rows[i]; double k=((r[0]+r[2])/2-305.277313)*5500/(513.393310-305.277313);
            double free=pow(10,(594.88-r[1])/52.02),mrev=pow(10,(594.88-r[3])/52.02);
            ratios[i]=free/mrev;
            rows[i]=new double[]{k,free,mrev};
        }
        Arrays.sort(ratios);
        System.out.printf("NMR median gain %.4f, range %.4f ... %.4f%n",
            (ratios[6]+ratios[7])/2,ratios[0],ratios[13]);
        try(var f=output("spin_fits","series,train_n,a_log,b_power,max_abs_holdout_pct")){
            for(int y=1;y<=2;y++) for(int m:new int[]{9,10,11,n}){
                var fit=fit(rows,m,y,0,true); double err=0;
                for(int i=m;i<n;i++)
                    err=max(err,abs(rows[i][y]/fit.estimate(log(rows[i][0]))-1));
                f.printf("%s,%d,%.8f,%.8f,%s%n",y==1?"free":"MREV16",m,fit.a,fit.b,
                        m==n?"":String.format("%.5f",100*err));
            }
        }
        var fa=fit(rows,10,1,0,true);var fb=fit(rows,10,2,0,true);
        try(var out=output("spins","K,free_per_ms,mrev_per_ms,free_us,mrev_us,gain,split,free_pred,mrev_pred,free_diff_pct,mrev_diff_pct")){
            int i=0;
            for(var r:rows){
                double x=log(r[0]),a=fa.estimate(x),b=fb.estimate(x);
                out.printf("%.4f,%.6f,%.6f,%.5f,%.5f,%.5f,%s,%.6f,%.6f,%.5f,%.5f%n",
                    r[0],r[1],r[2],1000/r[1],1000/r[2],r[1]/r[2],i++<10?"train":"check",
                    a,b,100*(r[1]/a-1),100*(r[2]/b-1));
            }
        }
    }
    // Key: 0 weak f, 1 weak K, 2 strong f, 3 strong K.
    record Point(double t,double v){}
    static double interpolate(List<Point> pts, double t,boolean geometric) {
        for(int i=1;i<pts.size();i++){
            var l=pts.get(i-1); var r=pts.get(i);
            if(t<l.t||t>r.t)continue;
            double q=(t-l.t)/(r.t-l.t);
            return geometric?l.v*pow(r.v/l.v,q):l.v+(r.v-l.v)*q;
        }
        throw new IllegalArgumentException("No extrapolation allowed");
    }
    // Invert the first rising segment reaching k, using the same interpolation as the time plots.
    static double firstTimeAtK(List<Point> size, double k, boolean logY) {
        for (int i=1; i<size.size(); i++) {
            Point a=size.get(i-1), b=size.get(i);
            if(a.v<=k && k<=b.v && a.v<b.v) {
                double frac=logY ? log(k/a.v)/log(b.v/a.v) : (k-a.v)/(b.v-a.v);
                return a.t+frac*(b.t-a.t);
            }
        }
        throw new IllegalArgumentException("K not reached");
    }
    static void echoes() throws IOException {
        List<List<Point>> curves=new ArrayList<>();
        for(int i=0;i<4;i++)curves.add(new ArrayList<>());
        try(var w=output("echo_points","p,quantity,t_ms,value")){
            for(var r:read("echo_markers")){
                boolean isK=r[1]==1; double x=r[2], y=r[3];
                double t=isK?(x-208.075)*.9/(291.406-208.075):(x-82.5922)*.9/(168.852-82.5922);
                double v=isK?pow(10,1+(151.8975-y)*2/(151.8975-95.615)):pow(10,(76.311-y)*2/(149.633-76.311));
                curves.get((r[0]>.01?2:0)+(int)r[1]).add(new Point(t,v));
                w.printf("%.4f,%s,%.7f,%.8f%n",r[0],isK?"K":"f",t,v);
            }
        }
        try(var w=output("echo_times","interpolation,t_ms,f_weak,K_weak,f_strong,K_strong,f_ratio,K_ratio")){
            for(boolean logY:new boolean[]{true,false}) for(double t:new double[]{.3,.4,.5,.6}){
                double[] v=curves.stream().mapToDouble(c->interpolate(c,t,logY)).toArray();
                w.printf("%s,%.2f,%.7f,%.4f,%.7f,%.4f,%.4f,%.4f%n",logY?"log":"linear",t,
                    v[0],v[1],v[2],v[3],v[0]/v[2],v[1]/v[3]);
            }
        }
        try(var w=output("echo_equal_K","interpolation,K,t_weak_ms,f_weak,t_strong_ms,f_strong,f_ratio")){
            for(boolean logY:new boolean[]{true,false}) for(double k:new double[]{20,30,40,50,60,70}){
                double ta=firstTimeAtK(curves.get(1),k,logY),tb=firstTimeAtK(curves.get(3),k,logY);
                double fa=interpolate(curves.get(0),ta,logY),fb=interpolate(curves.get(2),tb,logY);
                w.printf("%s,%.0f,%.7f,%.7f,%.7f,%.7f,%.5f%n",logY?"log":"linear",k,ta,fa,tb,fb,fa/fb);
            }
        }
    }
    // Recover y ordinates of a dashed polyline. Least squares, knots at marker abscissae.
    static double[] solve(double[][] a){
        int n=a.length;
        for(int k=0;k<n;k++){
            int p=k;
            for(int i=k+1;i<n;i++)if(abs(a[i][k])>abs(a[p][k]))p=i;
            double[] tmp=a[p];a[p]=a[k];a[k]=tmp;
            double d=a[k][k]; if(abs(d)<1e-10)throw new IllegalStateException("Singular matrix");
            for(int j=n;j>=k;j--)a[k][j]/=d;
            for(int i=0;i<n;i++)if(i!=k){
                double u=a[i][k];
                for(int j=k;j<=n;j++)a[i][j]-=u*a[k][j];
            }
        }
        return Arrays.stream(a).mapToDouble(r->r[n]).toArray();
    }
    static void otoc() throws IOException {
        var m=read("otoc_markers");var dash=read("otoc_dashes");
        int n=m.length;double[][] a=new double[n][n+1], X=new double[dash.length][n];
        for(int d=0;d<dash.length;d++){
            double x=dash[d][0]; int l=0;
            while(l<n-2&&x>m[l+1][1])l++;
            double u=(x-m[l][1])/(m[l+1][1]-m[l][1]);
            if(u<0||u>1)throw new IllegalArgumentException("Check dash bounds");
            X[d][l]=1-u; X[d][l+1]=u;
            for(int i=0;i<n;i++){
                for(int j=0;j<n;j++)a[i][j]+=X[d][i]*X[d][j];
                a[i][n]+=X[d][i]*dash[d][1];
            }
        }
        var y=solve(a); double rss=0;
        for(int d=0;d<dash.length;d++){
            double err=-dash[d][1];
            for(int i=0;i<n;i++)err+=X[d][i]*y[i];
            rss+=err*err;
        }
        System.out.printf("OTOC dash centers RMS residual %.4f px%n",sqrt(rss/dash.length));
        try(var w=output("otoc","ND,Pauli_terms_approx,y_sim_px,fluct_expt,fluct_sim,ratio")){
            for(int i=0;i<n;i++){
                double u=pow(10,(65.5-m[i][2])/341),v=pow(10,(65.5-y[i])/341);
                w.printf("%.0f,%.4f,%.4f,%.7f,%.7f,%.6f%n",m[i][0],pow(2,.79*m[i][0]),y[i],u,v,u/v);
            }
        }
    }
    static void control() throws IOException {
        var rows=read("rydberg");
        try(var w=output("rydberg_check","series,a_log,b_log,pred_20,se_pred,measured,se_meas,z")){
            for(int j:new int[]{1,3}){
                var fit=fit(rows,4,j,j+1,false);double pred=fit.estimate(20),se=fit.sigma(20);
                double obs=rows[4][j],s=rows[4][j+1];
                w.printf("%s,%.8f,%.8f,%.7f,%.7f,%.5f,%.5f,%.6f%n",j==1?"raw":"inferred",fit.a,
                    fit.b,pred,se,obs,s,(obs-pred)/hypot(se,s));
            }
        }
        var r=read("ions")[0];double t=r[0],s=r[1],tau=r[2],e=r[3],k=r[4];
        try(var w=output("ion_check","pred_ms,se_pred_ms,z,extra_rate_per_sec,upper95_per_sec")){
            w.printf("%.6f,%.6f,%.6f,%.6f,%.6f%n",tau/k,e/k,(t-tau/k)/hypot(s,e/k),
                1000*(1/t-k/tau),1000*(1/(t-1.96*s)-k/(tau+1.96*e)));
        }
    }
    public static void main(String[] args) throws IOException {
        Locale.setDefault(Locale.ROOT);
        Files.createDirectories(Path.of("results"));
        spins(); echoes(); otoc(); control();
    }
}
