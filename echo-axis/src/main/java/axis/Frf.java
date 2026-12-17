package axis;

import java.nio.file.*;
import java.io.*;
import java.util.*;
import static java.lang.StrictMath.*;
import static java.util.Locale.ROOT;

/** Four-shot phase transport and a control without field rotation. */
public final class Frf {
    static final double T=2/.48, K=2*PI*.48, PIX=1/25.364285714285714;
    record Point(int panel,int shot,double t,double phase,double mid){}
    record Mode(String name,double trim,boolean mid,double decay,double jitter,int mask){}

    record Fit(double[] coef,double rss){}
    static double dot(double[] a,double[] b){
        double r=0;for(int i=0;i<a.length;i++)r+=a[i]*b[i];return r;
    }
    // Twice-modified Gram-Schmidt. Column-major design. Optional in-place
    // Frisch-Waugh-Lovell projection of nuisance columns from held-out shapes.
    static Fit fit(double[][] x,double[] y,double[][]... subtract){
        int p=x.length;
        double[][] r=new double[p][p],q=new double[p][];
        double[] b=new double[p],z=y.clone();
        for(int j=0;j<p;j++){
            q[j]=x[j].clone();
            for(int pass=0;pass<2;pass++)for(int h=0;h<j;h++){
                double c=dot(q[h],q[j]);r[h][j]+=c;
                for(int i=0;i<z.length;i++)q[j][i]-=c*q[h][i];
            }
            r[j][j]=sqrt(dot(q[j],q[j]));
            if(r[j][j]<1e-9)throw new ArithmeticException("rank");
            for(int i=0;i<z.length;i++)q[j][i]/=r[j][j];
            b[j]=dot(q[j],z);
            for(int i=0;i<z.length;i++)z[i]-=b[j]*q[j][i];
            for(var xx:subtract)for(var v:xx){
                double c=dot(q[j],v);
                for(int i=0;i<z.length;i++)v[i]-=c*q[j][i];
            }
        }
        for(int j=p-1;j>=0;j--){
            for(int h=j+1;h<p;h++)b[j]-=r[j][h]*b[h];
            b[j]/=r[j][j];
        }
        return new Fit(b,dot(z,z));
    }
    static List<Point> points=new ArrayList<>();
    static PrintWriter out(String name,String header)throws Exception{
        PrintWriter w=new PrintWriter(Files.newBufferedWriter(Path.of("results/frf_"+name+".csv")));
        w.println(header);return w;
    }
    // Fit each baseline locally, in training AND held-out curves. The reported
    // error predicts only extra shape left after this projection.
    record Trace(int panel,int shot,double[] t,double[] z,double[][] freq,double[][] read){}
    static Trace trace(int a,int k,Mode mode,PrintWriter ctrl){
        var pts=points.stream().filter(p->p.panel==a&&p.shot==k&&p.t>=mode.trim&&p.t<=T-mode.trim).toList();
        int n=pts.size(),d=k%2==0?1:-1, s=k<2?1:-1;
        double[][] h=new double[mode.decay<0?6:8][n],f=new double[4][n],r=new double[4][n];
        double[] y=new double[n],t=new double[n];
        for(int i=0;i<n;i++){
            var p=pts.get(i);y[i]=mode.mid?p.mid:p.phase;t[i]=p.t;
            double shift=mode.mask==-1?PIX*(k+1):mode.jitter*((mode.mask&(1<<k))==0?-1:1);
            double u=K*(p.t+shift);
            h[0][i]=1;h[1][i]=p.t;
            for(int m=1;m<=2;m++){h[2*m][i]=sin(m*u);h[2*m+1][i]=cos(m*u);}
            if(h.length>6){
                double w=mode.decay>0?exp(-p.t/mode.decay):1;
                h[6][i]=w*sin(2*PI*1.39*p.t);h[7][i]=w*cos(2*PI*1.39*p.t);
            }
            for(int m=3;m<=4;m++){
                int j=2*(m-3),b=m==3?s:1;
                f[j][i]=b*sin(m*u);f[j+1][i]=-b*d*cos(m*u);
                r[j][i]=b*cos(m*u);r[j+1][i]=b*d*sin(m*u);
            }
        }
        double[] z=y.clone();
        var nuisance=fit(h,y,new double[][]{z},f,r);
        double[] b=nuisance.coef;
        if(ctrl!=null)ctrl.printf(ROOT,"%s,%d,%d,%d,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f%n",
            mode.name,a,k+1,n,b[2]*1000,b[3]*1000,b[3]*1000*d*s,
            b[4]*1000,b[5]*1000,hypot(b[4],b[5])*1000,1000*sqrt(nuisance.rss/n));
        return new Trace(a,k,t,z,f,r);
    }
    static double[] estimate(List<Trace> train,boolean read) {
        int n=train.stream().mapToInt(q->q.z.length).sum(),i=0;
        double[][] x=new double[4][n];double[] y=new double[n];
        for(Trace q:train){
            for(int j=0;j<4;j++)System.arraycopy((read?q.read:q.freq)[j],0,x[j],i,q.z.length);
            System.arraycopy(q.z,0,y,i,q.z.length);i+=q.z.length;
        }
        return fit(x,y).coef;
    }
    static double predict(double[][] x,double[] b,int i){
        double r=0;for(int j=0;j<b.length;j++)r+=x[j][i]*b[j];return r;
    }
    static String fmt(double v){return String.format(ROOT,"%.8f",v);}
    static void analyze(Mode mode,PrintWriter results,PrintWriter ctrl,PrintWriter held,PrintWriter coeff){
        List<Trace> all=new ArrayList<>();
        for(int a=0;a<2;a++)for(int k=0;k<4;k++)all.add(trace(a,k,mode,ctrl));
        for(int panel=0;panel<2;panel++){
            final int a=panel;
            double[] bb=estimate(all.stream().filter(q->q.panel==a).toList(),false);
            coeff.printf(ROOT,"%s,%d",mode.name,panel);
            for(double v:bb)coeff.print(","+fmt(v*1000));
            coeff.println();
            for(boolean cross:new boolean[]{false,true}){
                int n=0;double[] ss=new double[3];
                for(Trace q:all)if(q.panel==panel){
                    var train=all.stream().filter(p->cross?p.panel!=a:p.panel==a&&p.shot!=q.shot).toList();
                    double[] cf=estimate(train,false),cr=estimate(train,true);
                    for(int i=0;i<q.z.length;i++){
                        double z=q.z[i],f=predict(q.freq,cf,i),r=predict(q.read,cr,i);
                        ss[0]+=z*z;ss[1]+=(z-f)*(z-f);ss[2]+=(z-r)*(z-r);n++;
                        if(!cross&&mode.name.equals("base"))
                            held.printf(ROOT,"%d,%d,%.8f,%.8f,%.8f,%.8f%n",a,q.shot+1,q.t[i],1000*z,1000*f,1000*r);
                    }
                }
                results.printf(ROOT,"%s,%s,%d,%d",mode.name,cross?"panel":"shot",a,n);
                for(double s:ss)results.print(","+fmt(1000*sqrt(s/n)));
                results.println();
            }
        }
    }
    static double[][] basis(double[] t,double f,double decay) {
        double[][] x=new double[4][t.length];
        for(int i=0;i<t.length;i++){
            double a=2*PI*f*t[i]/1000,w=exp(-t[i]/decay);
            x[0][i]=1;x[1][i]=t[i];x[2][i]=w*sin(a);x[3][i]=w*cos(a);
        }
        return x;
    }
    static void control()throws Exception{
        var pts=Files.readAllLines(Path.of("data/frf_off.csv")).stream().skip(1).map(l->l.split(",")).toList();
        try(var out=out("off_fit","cut_ms,n,mode,frequency_Hz,tau_ms,rms_ns,amplitude_ns")){
            for(double cut:new double[]{0.02,0.05,0.1}){
                var selected=pts.stream().filter(p->Double.parseDouble(p[0])>=cut).toList();
                double[] t=selected.stream().mapToDouble(p->Double.parseDouble(p[0])).toArray();
                double[] y=selected.stream().mapToDouble(p->Double.parseDouble(p[1])*1000).toArray();
                for(int freq:new int[]{0,1390,1440,1920}){
                    double best=1e80,ff=0,tt=0,amp=0;
                    for(int f=freq==0?1200:freq;f<=(freq==0?1600:freq);f+=2){
                        for(int h=15;h<=150;h++){
                            var o=fit(basis(t,f,h*.01),y);
                            if(o.rss<best){ff=f;tt=h*.01;best=o.rss;amp=hypot(o.coef[2],o.coef[3]);}
                        }
                    }
                    out.printf(ROOT,"%.2f,%d,%s,%.0f,%.2f,%.8f,%.8f%n",cut,t.length,
                        freq==0?"scan":"fixed",ff,tt,sqrt(best/t.length),amp);
                }
            }
        }
    }
    // Relative energy of a test waveform that can be fitted by the beat after
    // removing a constant, slope and two lower harmonics, averaged over phase.
    static void overlap()throws Exception{
        try(var out=out("overlap","cycles,harmonic,tau_ms,energy_fraction")){
            for(int cyc:new int[]{2,4,6,8,10})for(int m:new int[]{3,4})for(double tau:new double[]{0,.5,1,3}){
                int n=cyc*128;
                double[][] h=new double[8][n],g=new double[2][n];
                for(int i=0;i<n;i++){
                    double t=(i+.5)/128/.48,u=K*t,w=tau==0?1:exp(-t/tau);
                    h[0][i]=1;h[1][i]=t;
                    for(int r=1;r<=2;r++){h[2*r][i]=sin(r*u);h[2*r+1][i]=cos(r*u);}
                    h[6][i]=w*sin(2*PI*1.39*t);h[7][i]=w*cos(2*PI*1.39*t);
                    g[0][i]=sin(m*u);g[1][i]=cos(m*u);
                }
                double a=0,b=0;
                for(double[] v:g){a+=fit(Arrays.copyOf(h,6),v).rss;b+=fit(h,v).rss;}
                out.printf(ROOT,"%d,%d,%.2f,%.10f%n",cyc,m,tau,1-b/a);
            }
        }
    }
    public static void run()throws Exception{
        points.clear();
        var source=Files.readAllLines(Path.of("data/frf_trace.csv"));
        if(source.size()!=838)throw new IOException("unexpected number of digitized values");
        for(String line:source.subList(1,source.size())){
            String[] v=line.split(",");
            points.add(new Point(Integer.parseInt(v[0]),Integer.parseInt(v[1])-1,
                Double.parseDouble(v[3]),Double.parseDouble(v[7]),Double.parseDouble(v[8])));
        }
        try(var tab=out("scores","mode,holdout,panel,n,zero_mrad,frequency_mrad,readout_mrad");
            var ctrl=out("control","mode,panel,shot,n,s1_mrad,c1_mrad,aligned_c1_mrad,s2_mrad,c2_mrad,amp2_mrad,rms_mrad");
            var held=out("heldout","panel,shot,local_ms,residual_mrad,frequency_mrad,readout_mrad");
            var coeff=out("coeff","mode,panel,C3_mrad,S3_mrad,C4_mrad,S4_mrad")){
            var modes=new ArrayList<Mode>();
            modes.add(new Mode("base",2*PIX,false,-1,0,0));
            modes.add(new Mode("mid",2*PIX,true,-1,0,0));
            modes.add(new Mode("full",0,false,-1,0,0));
            modes.add(new Mode("edge",5*PIX,false,-1,0,0));
            for(double tau:new double[]{0,.5,1,3})modes.add(new Mode("beat"+tau,2*PIX,false,tau,0,0));
            for(int j=0;j<16;j++)modes.add(new Mode("pixel"+j,2*PIX,false,-1,PIX,j));
            modes.add(new Mode("ramp",2*PIX,false,-1,0,-1));
            for(var mode:modes)analyze(mode,tab,ctrl,held,coeff);
        }
        control();overlap();
    }
}
