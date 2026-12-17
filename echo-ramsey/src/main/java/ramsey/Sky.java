package ramsey;

import java.nio.file.*;
import java.util.*;
import java.io.*;
import static java.lang.StrictMath.*;

/** Test a fixed celestial cubic template against freely refitted nuisance terms. */
public final class Sky {
    static final long START=1643241600L, CUT=19*86400L; // 2022-01-27 and 2022-02-15 UTC
    static final double TWOPI=2*PI, STAR=86164.0905, CHI=toRadians(102.1);
    static final int L=9;
    static final double[][] phases=new double[L][8], circle=new double[L][3];
    static {
        for(int i=0;i<L;i++){
            double a=TWOPI*i/L;
            circle[i]=new double[]{sin(CHI)*cos(a),sin(CHI)*sin(a),cos(CHI)};
            for(int j=0;j<8;j+=2) {
                phases[i][j]=2*cos(a*(1+j/2))/L;
                phases[i][j+1]=2*sin(a*(1+j/2))/L;
            }
        }
    }
    record Row(long t,int n,double y) {}
    private static double dot(double[] v,double[] u) {
        double x=0;for(int i=0;i<v.length;i++)x+=v[i]*u[i];return x;
    }
    /** Project mean levels and solar waves out of y and all eight candidate columns. */
    static final class Sample {
        final double[][] g=new double[8][8];
        final double[] b=new double[8];
        final String name;
        final double rss;
        int counts,rows,dates;
        Sample(String name,List<Row> r) {
            this.name=name;rows=r.size();
            double[][] x=new double[17][rows],sum=new double[39][17];
            int[] total=new int[39];
            for(int i=0;i<rows;i++){
                Row u=r.get(i);
                int day=(int)(u.t/86400);
                if(total[day]==0)dates++;
                counts+=u.n;total[day]+=u.n;
                for(int j=0;j<16;j+=2) {
                    double a=TWOPI*(1+(j%8)/2)*u.t/(j<8?86400.:STAR);
                    x[j][i]=cos(a);x[j+1][i]=sin(a);
                }
                x[16][i]=u.y;
                for(int j=0;j<17;j++)sum[day][j]+=u.n*x[j][i];
            }
            for(int i=0;i<rows;i++) {
                Row u=r.get(i);int d=(int)(u.t/86400);
                for(int j=0;j<17;j++)x[j][i]=sqrt(u.n)*(x[j][i]-sum[d][j]/total[d]);
            }
            for(int j=0;j<8;j++) {
                double h=sqrt(dot(x[j],x[j]));
                if(h<1e-10)throw new IllegalStateException("Rank");
                for(int i=0;i<rows;i++)x[j][i]/=h;
                for(int k=j+1;k<17;k++) {
                    double c=dot(x[j],x[k]);
                    for(int i=0;i<rows;i++)x[k][i]-=c*x[j][i];
                }
            }
            rss=dot(x[16],x[16]);
            for(int i=0;i<8;i++){
                b[i]=dot(x[8+i],x[16]);
                for(int j=0;j<8;j++)g[i][j]=dot(x[8+i],x[8+j]);
            }
        }
        double quadratic(double[] v){
            double r=0;for(int i=0;i<8;i++)r+=v[i]*dot(g[i],v);return r;
        }
        double residual(double[] v){return rss+quadratic(v)-2*dot(b,v);}
        double[] free(){ // unrestrained four waves, Cholesky solution
            double[][] l=new double[8][8];double[] y=b.clone();
            for(int i=0;i<8;i++){
                for(int j=0;j<=i;j++){
                    double a=g[i][j];
                    for(int k=0;k<j;k++)a-=l[i][k]*l[j][k];
                    if(i==j)l[i][j]=sqrt(a);else l[i][j]=a/l[j][j];
                }
                for(int j=0;j<i;j++)y[i]-=l[i][j]*y[j];
                y[i]/=l[i][i];
            }
            for(int i=7;i>=0;i--){
                for(int j=i+1;j<8;j++)y[i]-=l[j][i]*y[j];
                y[i]/=l[i][i];
            }
            return y;
        }
    }
    /** Active ZYZ rotation. A spherical quartic is band-limited to order four.
        Nine evenly spaced directions recover its exact oscillating terms. */
    static double[] coefficients(double[] a){
        double ca=cos(a[0]),sa=sin(a[0]),cb=cos(a[1]),sb=sin(a[1]),cg=cos(a[2]),sg=sin(a[2]);
        double[] v=new double[8];
        for(int i=0;i<L;i++){
            double[] n=circle[i];
            double x=cg*n[0]-sg*n[1],y=sg*n[0]+cg*n[1],u=cb*x+sb*n[2];
            double q=ca*u-sa*y,r=sa*u+ca*y,z=-sb*x+cb*n[2];
            double f=q*q*q*q+r*r*r*r+z*z*z*z-0.6;
            for(int j=0;j<8;j++)v[j]+=phases[i][j]*f;
        }
        return v;
    }
    record Point(double[] x,double gain) {}
    static Point at(Sample s,double[] x) {
        double[] v=coefficients(x);
        double a=dot(s.b,v);
        return new Point(x,a*a/s.quadratic(v));
    }
    static Point along(Sample s,double[] x,double[] y,double f) {
        double[] a=new double[3];
        for(int i=0;i<3;i++)a[i]=x[i]+f*(y[i]-x[i]);
        return at(s,a);
    }
    static final Comparator<Point> better=Comparator.comparingDouble(Point::gain).reversed();
    static Point local(Sample s,Point seed) {
        Point[] p={seed,null,null,null};
        for(int j=0;j<3;j++){
            double[] v=seed.x.clone();v[j]+=.08;
            p[j+1]=at(s,v);
        }
        for(int pass=0;pass<350;pass++){
            Arrays.sort(p,better);
            double[] mean=new double[3];double range=0;
            for(int i=0;i<3;i++)for(int j=0;j<3;j++){
                mean[i]+=p[j].x[i]/3;
                range=max(range,abs(p[j+1].x[i]-p[0].x[i]));
            }
            if(range<2e-9)break;
            Point r=along(s,mean,p[3].x,-1);
            if(r.gain>p[0].gain) {
                Point e=along(s,mean,r.x,2);
                p[3]=e.gain>r.gain?e:r;
            } else if(r.gain>p[2].gain) p[3]=r;
            else {
                Point t=r.gain>p[3].gain?r:p[3];
                Point c=along(s,mean,t.x,.5);
                if(c.gain>t.gain)p[3]=c;
                else for(int j=1;j<4;j++)p[j]=along(s,p[0].x,p[j].x,.5);
            }
        }
        Arrays.sort(p,better);return p[0];
    }
    static double[] search(Sample s,PrintWriter out){
        Point best=null;
        // Two staggered grids. A signed permutation of cube axes permits
        // alpha in [0,pi/2] and cos(beta)>=1/sqrt(3).
        for(int k=0;k<2;k++){
            int na=k==0?12:16,nb=k==0?16:20,ng=k==0?48:64;
            double h=k==0?0:.5;
            List<Point> grid=new ArrayList<>();
            for(int i=0;i<na;i++)for(int j=0;j<=nb;j++)for(int l=0;l<ng;l++){
                double[] x={PI/2*(i+h)/na,acos(1-(1-1/sqrt(3))*(j+h)/(nb+h)),TWOPI*(l+h)/ng};
                grid.add(at(s,x));
            }
            List<Point> seeds=new ArrayList<>();
            for(int i=0;i<64;i++)seeds.add(grid.get((int)((i+.5)*grid.size()/64)));
            grid.sort(better);
            seeds.addAll(grid.subList(0,64));
            Point[] a=seeds.stream().map(x->local(s,x)).sorted(better).toArray(Point[]::new);
            int hits=0;for(Point v:a)if(a[0].gain-v.gain<1.e-8)hits++;
            out.printf(Locale.ROOT,"%s,%d,%d,%.12f,%d,%d,%.12f%n",s.name,k,grid.size(),grid.get(0).gain,seeds.size(),hits,a[0].gain);
            if(best==null||a[0].gain>best.gain)best=a[0];
        }
        return best.x;
    }
    static void compare(Sample train,Sample test,PrintWriter out,PrintWriter search,PrintWriter waves) {
        double[] euler=search(train,search),v=coefficients(euler);
        double a=dot(train.b,v)/train.quadratic(v);
        for(int j=0;j<8;j++)v[j]*=a;
        double[] free=train.free();
        if(train.residual(free)>train.residual(v)+1e-8)throw new IllegalStateException("Nested fits");
        for(int j=0;j<4;j++){
            waves.printf(Locale.ROOT,"%s,%d,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f%n",train.name,j+1,
                     v[2*j],v[2*j+1],hypot(v[2*j],v[2*j+1]),free[2*j],free[2*j+1],hypot(free[2*j],free[2*j+1]));
        }
        out.printf(Locale.ROOT,"%s,%s,%d,%d,%d,%d,%d,%d,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f%n",
          train.name,test.name,train.rows,train.counts,train.dates,test.rows,test.counts,test.dates,euler[0],euler[1],euler[2],a,
          train.rss-train.residual(v),train.rss-train.residual(free),test.rss,test.residual(v),test.residual(free),
          sqrt(test.rss/test.counts),sqrt(test.residual(v)/test.counts),sqrt(test.residual(free)/test.counts));
    }
    public static void run()throws Exception {
        var data=new ArrayList<Row>();
        var records=Files.readAllLines(Path.of("data/ion_runs.csv"));
        if(records.size()!=11999)throw new IOException("Unexpected row count");
        for(String line:records.subList(1,records.size())){
            String[] v=line.split(",");
            int n=Integer.parseInt(v[2]);
            if(n>0)data.add(new Row(Long.parseLong(v[0])-START,n,Double.parseDouble(v[1])/n));
        }
        var all=new Sample("all",data);
        var first=new Sample("early",data.stream().filter(r->r.t<CUT).toList());
        var last=new Sample("late",data.stream().filter(r->r.t>=CUT).toList());
        if(all.rows!=11840||all.counts!=341141||first.rows!=5970)throw new IOException("Archive mismatch");
        try(var out=new PrintWriter("results/sky_fit.csv");var opt=new PrintWriter("results/sky_search.csv");
            var waves=new PrintWriter("results/sky_waves.csv")){
            out.println("train,test,train_rows,train_cycles,train_dates,test_rows,test_cycles,test_dates,alpha_rad,beta_rad,gamma_rad,scale,fit_drop_cube,fit_drop_free,rss_null,rss_cube,rss_free,rmse_null,rmse_cube,rmse_free");
            opt.println("train,grid,grid_points,grid_best,starts,near_best,refined_best");
            waves.println("train,m,cube_cos,cube_sin,cube_amplitude,free_cos,free_sin,free_amplitude");
            compare(all,all,out,opt,waves);compare(first,last,out,opt,waves);compare(last,first,out,opt,waves);
        }
    }
    public static void main(String[] args)throws Exception {run();}
}
