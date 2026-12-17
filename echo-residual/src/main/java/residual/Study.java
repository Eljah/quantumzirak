package residual;

import java.util.*;
import java.io.*;
import java.nio.file.*;
import static java.lang.StrictMath.*;
import static residual.Fit.*;

public final class Study {
    static PrintWriter out(String name,String header)throws Exception {
        var w=new PrintWriter(Files.newBufferedWriter(Path.of("results/"+name+".csv")));
        w.println(header);return w;
    }
    record Signal(int column,double f,double rms,double phase) {
        double[] vector(Axis axis) {
            double[] y=target(column);
            if(rms==0)return y;
            // Illustrative continuous perturbation, standardized using only the training design.
            double[] x=new double[N];
            for(int j=0;j<32;j++)x[j]=cos(2*PI*.04*j*f+phase);
            double scale=rms/sqrt(loss(axis.train().m(),x)/axis.train().n());
            for(int j=0;j<P;j++)y[j]=x[j]*scale;
            return y;
        }
    }
    static final Signal REAL=new Signal(64,0,0,0),SHIFT=new Signal(65,0,0,0);
    static double search(List<Mode> modes,int order,Signal signal,PrintWriter w){
        var gains=new LinkedHashMap<String,double[]>();
        for(var mode:modes)if(SEARCH.contains(mode.file())){
            var gain=new double[GRID.length];
            var base=basis(mode.rabi(),0,order);
            int n=0;
            for(var axis:mode.axes()){
                var m=axis.train().m();
                var target=signal.vector(axis);
                n+=axis.train().n();
                double a=loss(m,fit(m,base,target));
                for(int i=0;i<GRID.length;i++){
                    var z=basis(mode.rabi(),GRID[i],order);
                    gain[i]+=a-loss(m,fit(m,z,target));
                }
            }
            for(int i=0;i<GRID.length;i++)gain[i]/=n;
            gains.put(mode.file(),gain);
        }
        if(gains.size()!=3||GRID.length!=172)throw new IllegalStateException("grid incomplete");
        double max=-Double.MAX_VALUE,candidate=0;
        for(int i=0;i<GRID.length;i++){
            double least=Double.POSITIVE_INFINITY;
            for(var g:gains.values())least=min(least,g[i]);
            if(least>max){max=least;candidate=GRID[i];}
            if(w!=null)for(var e:gains.entrySet())
                w.printf("%s,%.3f,%.13f,%.13f%n",e.getKey(),GRID[i],e.getValue()[i],least);
        }
        return candidate;
    }
    record Score(int n,double base,double full,double gain,double se,int hits,double p){}
    static Score evaluate(Mode mode,boolean odd,int order,double f,Signal signal,boolean test,PrintWriter clusters){
        double[][] z0=basis(mode.rabi(),0,order),z1=basis(mode.rabi(),f,order);
        var first=mode.axes().get(0).tests(odd);
        int k=first.size();
        double[] c=new double[k],a=new double[k],b=new double[k];
        for(var axis:mode.axes()){
            var m=axis.train().m();var y=signal.vector(axis);
            double[] u=fit(m,z0,y),v=fit(m,z1,y);
            var rows=axis.tests(odd);
            for(int j=0;j<k;j++){
                var r=rows.get(j);
                if(r.time()!=first.get(j).time())throw new IllegalStateException("bad alignment");
                c[j]+=r.n();
                a[j]+=loss(r.m(),u);b[j]+=loss(r.m(),v);
            }
        }
        int n=0;double sa=0,sb=0,d=0,se=0;double[] diff=new double[k];
        for(int j=0;j<k;j++){
            n+=(int)c[j];sa+=a[j];sb+=b[j];d+=diff[j]=a[j]-b[j];
            if(clusters!=null)clusters.printf("%s,%s,%d,%d,%.13f,%.13f,%.13f%n",
                    mode.file(),odd?"odd":"main",first.get(j).time(),(int)c[j],a[j],b[j],diff[j]);
        }
        if(k<2)throw new IllegalStateException("empty sample");
        for(int j=0;j<k;j++)se+=pow(diff[j]-c[j]*(d/n),2);
        se=sqrt(se*k/(k-1))/n;
        int hits=0;
        if(test){
            var rng=new Random(250172L);
            for(int i=0;i<19999;i++){
                double s=0;
                for(double x:diff)s+=rng.nextBoolean()?x:-x;
                if(s>=d-1e-10)hits++;
            }
        }
        return new Score(n,sa/n,sb/n,d/n,se,hits,test?(hits+1.)/20000:Double.NaN);
    }
    public static void main(String[] args)throws Exception {
        Locale.setDefault(Locale.ROOT);
        Files.createDirectories(Path.of("results"));
        Rabi.run();
        Anchor.run();
        var modes=data();
        double f;
        try(var w=out("scan","file,f_mhz,train_gain,min_gain")){
            f=search(modes,1,REAL,w);
        }
        System.out.println("Common training candidate MHz "+f);
        try(var w=out("test","file,sample,f_mhz,n,base_mse,full_mse,gain,se,hits,p");
            var c=out("clusters","file,sample,t_ns,n,sse_base,sse_full,delta")){
            for(var mode:modes)for(boolean odd:new boolean[]{false,true}){
                if(odd&&mode.axes().get(0).odd().isEmpty())continue;
                Score r=evaluate(mode,odd,1,f,REAL,true,c);
                w.printf("%s,%s,%.3f,%d,%.13f,%.13f,%.13f,%.13f,%d,%.5f%n",
                    mode.file(),odd?"odd":"main",f,r.n,r.base,r.full,r.gain,r.se,r.hits,r.p);
            }
        }
        Direction.run(modes);
        Controls.run(modes,f);
    }
}
