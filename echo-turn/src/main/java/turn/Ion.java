package turn;

import java.io.IOException;
import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import static java.lang.Math.*;

/** Roos et al., Fig. 3(a). Frequencies in Hz, angles in degrees except the perturbation coefficients. */
public final class Ion {
    record Scale(double offset,double slope) { double decode(double t) {return (t-offset)/slope;} }
    record Point(int id,double a,double f){}
    record Fit(double[] b,double rss,double vv,double vw,double ww) {}
    record Comparison(Fit low,Fit high,double f,double prob) {}
    static List<String[]> data(String s)throws IOException {
        return Files.readAllLines(Path.of("data/ion_"+s+".csv")).stream().skip(1).map(t->t.split(",")).toList();
    }
    static Scale scale(String axis,boolean endpoints)throws IOException {
        var ticks=data("ticks").stream().filter(t->t[0].equals(axis)).toList();
        double n=0,x=0,y=0,xx=0,xy=0;
        for(int i=0;i<ticks.size();i++){
            if(endpoints && i!=0 && i!=ticks.size()-1)continue;
            double a=Double.parseDouble(ticks.get(i)[1]),b=Double.parseDouble(ticks.get(i)[2]);
            n++; x+=a;y+=b;xx+=a*a;xy+=a*b;
        }
        double m=(xy-x*y/n)/(xx-x*x/n);
        return new Scale((y-x*m)/n,m);
    }
    static Point[] points(boolean endpoints)throws IOException {
        Scale a=scale("deg",endpoints),y=scale("Hz",endpoints);
        return data("markers").stream().map(t->new Point(Integer.parseInt(t[0]),a.decode(Double.parseDouble(t[1])),
            y.decode(Double.parseDouble(t[2])))).toArray(Point[]::new);
    }
    static double[] basis(double deg){
        double a=toRadians(2*deg);
        return new double[]{1,cos(a),sin(a),cos(2*a),sin(2*a)};
    }
    static double predict(double[] b, double a){
        double[] r=basis(a);
        double z=0;for(int i=0;i<b.length;i++)z+=r[i]*b[i];return z;
    }
    static Fit fit(Point[] pts,int k) {
        // Modified Gram-Schmidt with reorthogonalization. Rows of R inverse give the covariance factors.
        int n=pts.length;
        double[][] q=new double[k][n],r=new double[k][k],ri=new double[k][k];
        double[] y=new double[k],b=new double[k];
        for(int i=0;i<n;i++){
            double[] v=basis(pts[i].a);
            for(int j=0;j<k;j++)q[j][i]=v[j];
        }
        for(int j=0;j<k;j++){
            for(int pass=0;pass<2;pass++)for(int l=0;l<j;l++){
                double s=0;for(int i=0;i<n;i++)s+=q[l][i]*q[j][i];
                r[l][j]+=s;
                for(int i=0;i<n;i++)q[j][i]-=s*q[l][i];
            }
            for(double z:q[j])r[j][j]+=z*z;
            r[j][j]=sqrt(r[j][j]);
            if(r[j][j]<1e-9)throw new IllegalStateException("Deficient rank");
            for(int i=0;i<n;i++){q[j][i]/=r[j][j];y[j]+=q[j][i]*pts[i].f;}
        }
        for(int j=k-1;j>=0;j--){
            ri[j][j]=1/r[j][j];
            for(int m=j+1;m<k;m++)for(int l=j+1;l<=m;l++)ri[j][m]-=r[j][l]*ri[l][m]/r[j][j];
            for(int l=j;l<k;l++)b[j]+=ri[j][l]*y[l];
        }
        double rss=0;
        for(var p:pts){double z=p.f-predict(b,p.a);rss+=z*z;}
        double v=0,w=0,u=0;
        for(int i=0;i<k;i++){v+=ri[k-2][i]*ri[k-2][i];w+=ri[k-2][i]*ri[k-1][i];u+=ri[k-1][i]*ri[k-1][i];}
        double variance=rss/(n-k);
        return new Fit(b,rss,v*variance,w*variance,u*variance);
    }
    static Comparison compare(Point[] p){
        Fit a=fit(p,3), b=fit(p,5);
        int d=p.length-5;
        return new Comparison(a,b,(a.rss/b.rss-1)*d/2.,pow(b.rss/a.rss,d/2.));
    }
    static void row(PrintWriter o,String name,Point[] pts){
        Comparison t=compare(pts);Fit a=t.low,b=t.high;int d=pts.length-5;
        double maxEig=(b.vv+b.ww+hypot(b.vv-b.ww,2*b.vw))/2;
        double radius=sqrt(maxEig*d*(pow(20.,2./d)-1.));
        double amp=hypot(b.b[3],b.b[4]);
        o.printf(Locale.ROOT,"%s,%d,%d",name,pts.length,d);
        for(double z:new double[]{a.b[0],a.b[1],a.b[2],hypot(a.b[1],a.b[2]),toDegrees(atan2(a.b[2],a.b[1]))/2,
            b.b[0],b.b[1],b.b[2],b.b[3],b.b[4],amp,a.rss,b.rss,t.f,t.prob,b.vv,b.vw,b.ww,radius,amp+radius})o.printf(Locale.ROOT,",%.12g",z);
        o.println();
    }
    static PrintWriter out(String s,String header)throws IOException {
        var p=new PrintWriter(Files.newBufferedWriter(Path.of("results/ion_"+s+".csv")));p.println(header);return p;
    }
    static void stress(PrintWriter o,Point[] src,String mode,double a,double y){
        int n=src.length,m=(a==0||y==0)?n:2*n,cases=1<<m;
        double lo=Double.POSITIVE_INFINITY,hi=0,minP=1,maxP=0;int small=0;
        Point[] v=new Point[n];
        for(int bits=0;bits<cases;bits++){
            for(int i=0;i<n;i++){
                Point p=src[i];int j=a==0?i:n+i;
                v[i]=new Point(p.id,p.a+(1-2*(bits>>i & 1))*a,p.f+(1-2*(bits>>j & 1))*y);
            }
            Comparison t=compare(v);double amp=hypot(t.high.b[3],t.high.b[4]);
            lo=min(lo,amp);hi=max(hi,amp);minP=min(minP,t.prob);maxP=max(maxP,t.prob);if(t.prob<.05)small++;
        }
        o.printf(Locale.ROOT,"%s,%.12g,%.12g,%d,%.12g,%.12g,%.12g,%.12g,%d%n",mode,a,y,cases,lo,hi,minP,maxP,small);
    }
    // Search designs by worst-direction standard error of the two added quadratures.
    static final class Design {
        final double[] grid;
        final double[][] vectors;
        final int[] ids=new int[3];
        final double[][][] cov=new double[4][5][5];
        final double[][] work=new double[3][5];
        final int[] count=new int[4];
        final double[] best={0,Double.POSITIVE_INFINITY,Double.POSITIVE_INFINITY,Double.POSITIVE_INFINITY};
        final double[][] chosen=new double[4][3];
        static double worst(double[][] v){return sqrt((v[3][3]+v[4][4]+hypot(v[3][3]-v[4][4],2*v[3][4]))/2);}
        Design(Point[] pts,double[] angles){
            grid=angles;
            vectors=Arrays.stream(angles).mapToObj(Ion::basis).toArray(double[][]::new);
            // Form the initial full inverse by orthogonalizing unit responses with fit().
            for(int i=0;i<pts.length;i++){
                Point[] z=new Point[pts.length];
                for(int j=0;j<pts.length;j++)z[j]=new Point(pts[j].id,pts[j].a,i==j?1:0);
                double[] b=fit(z,5).b;
                for(int j=0;j<5;j++)for(int k=0;k<5;k++)cov[0][j][k]+=b[j]*b[k];
            }
            best[0]=worst(cov[0]);
            search(0,0);
        }
        void search(int depth,int start){
            double[][] v=cov[depth],next=cov[depth+1];
            double[] h=work[depth];
            for(int i=start;i<grid.length;i++){
                ids[depth]=i;double[] u=vectors[i];double den=1;
                for(int j=0;j<5;j++){
                    h[j]=0;
                    for(int k=0;k<5;k++)h[j]+=v[j][k]*u[k];
                    den+=u[j]*h[j];
                }
                for(int j=0;j<5;j++)for(int k=0;k<5;k++)next[j][k]=v[j][k]-h[j]*h[k]/den;
                int d=depth+1;double err=worst(next);count[d]++;
                if(err<best[d]-1e-12){best[d]=err;for(int j=0;j<d;j++)chosen[d][j]=grid[ids[j]];}
                if(d<3)search(d,i);
            }
        }
        void emit(PrintWriter o,String mode,double[] repeats){
            for(int d=1;d<=3;d++){
                o.printf(Locale.ROOT,"%s,%d,%d",mode,d,count[d]);
                for(int j=0;j<3;j++)o.printf(Locale.ROOT,j<d?",%.10f":",",chosen[d][j]);
                o.printf(Locale.ROOT,",%.12g,%.12g,%.12g,%.12g%n",best[0],best[d],best[0]/best[d],repeats[d]/best[d]);
            }
        }
    }
    static double[] grid(int n){double[] a=new double[n];for(int i=0;i<n;i++)a[i]=i;return a;}
    static void plan(Point[] pts)throws IOException {
        try(var o=out("design","pool,added,designs,first_deg,second_deg,third_deg,before_per_sigma,after_per_sigma,gain_vs_before,gain_vs_best_repeat")){
            Design repeated=new Design(pts,Arrays.stream(pts).mapToDouble(Point::a).toArray());
            repeated.emit(o,"repeat",repeated.best);
            new Design(pts,grid(118)).emit(o,"arc_117",repeated.best);
            new Design(pts,grid(180)).emit(o,"plane",repeated.best);
        }
    }
    public static void run()throws IOException {
        Files.createDirectories(Path.of("results"));
        Point[] src=points(false);if(src.length!=7)throw new IOException("Expected seven observations");
        plan(src);
        try(var stats=out("fit","case,n,df,base_offset_Hz,base_cos2_Hz,base_sin2_Hz,base_amplitude2_Hz,base_peak_deg,offset_Hz,cos2_Hz,sin2_Hz,cos4_Hz,sin4_Hz,amplitude4_Hz,rss2_Hz2,rss24_Hz2,F,p,cov_cc_Hz2,cov_cs_Hz2,cov_ss_Hz2,radius95_Hz,outer95_Hz");
            var obs=out("scan","path,angle_deg,frequency_Hz,base_Hz,extended_Hz,base_residual_Hz,extended_residual_Hz,shift_deg");
            var pert=out("corners","mode,da_deg,df_Hz,n,amp_min_Hz,amp_max_Hz,p_min,p_max,below_005")){
            row(stats,"main",src);
            for(Point p:src)row(stats,"drop_"+p.id,Arrays.stream(src).filter(q->q.id!=p.id).toArray(Point[]::new));
            row(stats,"end_ticks",points(true));
            row(stats,"common_3deg",Arrays.stream(src).map(p->new Point(p.id,p.a+3,p.f)).toArray(Point[]::new));
            Comparison ref=compare(src);double[] b=ref.high.b;
            double norm=b[1]*b[1]+b[2]*b[2];
            double eS=(b[1]*b[3]+b[2]*b[4])/norm,eC=(b[2]*b[3]-b[1]*b[4])/norm;
            Point[] corr=new Point[src.length];
            for(int i=0;i<src.length;i++){
                Point p=src[i];double d=toDegrees(eS*sin(toRadians(2*p.a))+eC*cos(toRadians(2*p.a)));
                corr[i]=new Point(p.id,p.a+d,p.f);
                double l=predict(ref.low.b,p.a),h=predict(ref.high.b,p.a);
                obs.printf(Locale.ROOT,"%d,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f%n",p.id,p.a,p.f,l,h,p.f-l,p.f-h,d);
            }
            row(stats,"calibration_example",corr);
            stress(pert,src,"plot_grid",.15/abs(scale("deg",false).slope),.15/abs(scale("Hz",false).slope));
            for(double a:new double[]{.01,.05,.1,.25,.5,1})stress(pert,src,"angle",a,0);
        }
    }
    public static void main(String[] args)throws IOException{run();}
}
