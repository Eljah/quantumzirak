package update;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.StrictMath.*;

/** Reanalysis of Blok et al., arXiv:1311.2899v1, figs. 2d, 3c, 4b. Aggregates only. */
public final class Blok {
    private static final int[] THETA={5,16,45};
    private static final String[] NAMES={"erased","random_projective","partial"};
    private record Pt(int group,int index,double phi,double y,double e){}
    private record Fit(double delta,double g,double[] a,double[] b,double sse){}
    private static boolean take(Pt p,int train){
        return train==2||train==p.index%2;
    }
    private static double visibility(int model,int group,double g){
        double t=toRadians(THETA[group]);
        return g*(model==0?0:model==1?1-sin(t):cos(t));
    }
    private static double[] basis(List<Pt> pts,double delta,double g,int model){
        double[] v=new double[3],x=new double[pts.size()];
        for(int j=0;j<3;j++)v[j]=visibility(model,j,g);
        int i=0;
        for(Pt p:pts){
            double ang=p.phi+toRadians(delta);
            x[i++]=cos(ang)/(1-v[p.group]*sin(ang));
        }
        return x;
    }
    private static Fit trial(List<Pt> pts,boolean bars,int train,int model,double delta,double g){
        double[] x=basis(pts,delta,g,model),a=new double[3],b=new double[3];
        double[][] m=new double[3][5];
        for(int i=0;i<pts.size();i++){
            Pt p=pts.get(i);
            if(!take(p,train))continue;
            double[] z=m[p.group];
            double w=bars?1/(p.e*p.e):1;
            z[0]+=w;z[1]+=w*x[i];z[2]+=w*x[i]*x[i];z[3]+=w*p.y;z[4]+=w*p.y*x[i];
        }
        for(int j=0;j<3;j++){
            double[] z=m[j];
            a[j]=(z[0]*z[4]-z[1]*z[3])/(z[0]*z[2]-z[1]*z[1]);
            b[j]=(z[3]-z[1]*a[j])/z[0];
        }
        double ss=0;
        for(int i=0;i<pts.size();i++){
            Pt p=pts.get(i);
            if(!take(p,train))continue;
            double r=(b[p.group]+a[p.group]*x[i]-p.y)/(bars?p.e:1);
            ss+=r*r;
        }
        return new Fit(delta,g,a,b,ss);
    }
    private static Fit fit(List<Pt> pts,boolean bars,int train,int model,double limit,boolean damp){
        Fit best=null;
        boolean free=model!=0&&damp;
        for(int d=-(int)(4*limit);d<=4*limit;d++){
            for(int i=free?0:145;i<=145;i++){
                double c=i<45?i*.02:.9+(i-45)*.001;
                Fit f=trial(pts,bars,train,model,d*.25,c);
                if(best==null||f.sse<best.sse)best=f;
            }
        }
        double dd=.25,dg=.001;
        for(int pass=0;pass<18;pass++){
            for(int attempt=0;attempt<24;attempt++){
            Fit center=best;
            for(int i=-4;i<=4;i++)for(int j=free?-4:0;j<=(free?4:0);j++){
                double d=center.delta+i*dd*.25,g=center.g+j*dg*.25;
                if(abs(d)>limit||g<0||g>1)continue;
                Fit f=trial(pts,bars,train,model,d,g);
                if(f.sse<best.sse)best=f;
            }
            if(center==best)break;
            }
            dd*=.5;dg*=.5;
        }
        return best;
    }
    private static PrintWriter out(String name,String title)throws IOException{
        var w=new PrintWriter(Files.newBufferedWriter(Path.of("results","blok_"+name+".csv")));
        w.println(title);return w;
    }
    private static void weak() throws IOException{
        List<Pt> pts=new ArrayList<>();
        for(String line:Files.readAllLines(Path.of("data/blok_weak.csv")).subList(1,79)){
            var a=line.split(",");
            int group=Arrays.binarySearch(THETA,Integer.parseInt(a[0]));
            pts.add(new Pt(group,Integer.parseInt(a[1]),toRadians(Double.parseDouble(a[2])),
                    Double.parseDouble(a[3]),Double.parseDouble(a[4])));
        }
        try(var w=out("fit","weights,limit_deg,damping,train,model,delta_deg,g,sse_train,n_train,sse_test,n_test,rmse_test,scale5,bias5,scale16,bias16,scale45,bias45");
            var v=out("pred","model,theta_deg,index,phi_deg,weak,bar,main,holdout")){
            for(int spec=0;spec<5;spec++){
                boolean bars=spec!=1,damp=spec!=4;
                int limit=spec==2?0:spec==3?20:10;
                for(int model=0;model<3;model++){
                    double[] values=new double[pts.size()];
                    for(int train=0;train<3;train++){
                        var f=fit(pts,bars,train,model,limit,damp);
                        double[] x=basis(pts,f.delta,f.g,model);
                        double ss=0,raw=0;int n=0;
                        for(int i=0;i<pts.size();i++){
                            Pt p=pts.get(i);
                            if(train<2&&take(p,train))continue;
                            double predicted=f.b[p.group]+f.a[p.group]*x[i],err=predicted-p.y;
                            n++;ss+=err*err/(bars?p.e*p.e:1);raw+=err*err;
                            if(train<2)values[i]=predicted;
                            if(spec==0&&train==2)v.printf(Locale.ROOT,"%s,%d,%d,%.6f,%.7f,%.7f,%.9f,%.9f%n",
                                NAMES[model],THETA[p.group],p.index,toDegrees(p.phi),p.y,p.e,predicted,values[i]);
                        }
                        w.printf(Locale.ROOT,"%s,%d,%s,%s,%s,%.9f,%.9f,%.8f,%d,%.8f,%d,%.9f",
                            bars?"bar":"equal",limit,damp?"free":"fixed",
                            train==2?"all":train==0?"even":"odd",NAMES[model],f.delta,f.g,f.sse,
                            train==2?n:pts.size()-n,ss,n,sqrt(raw/n));
                        for(int j=0;j<3;j++)w.printf(Locale.ROOT,",%.9f,%.9f",f.a[j],f.b[j]);
                        w.println();
                    }
                }
            }
        }
    }
    private static void feedback()throws IOException{
        Map<String,Map<Integer,Double>> data=new LinkedHashMap<>();
        for(String l:Files.readAllLines(Path.of("data/blok_readout.csv")).subList(1,51)){
            String[] t=l.split(",");
            data.computeIfAbsent(t[1],s->new TreeMap<>()).put(Integer.parseInt(t[2]),Double.parseDouble(t[3]));
        }
        double s1=sin(toRadians(20)),s2=2*s1/(1+s1*s1);
        try(var w=out("feedback","time_us,single,adaptive,fidelity,gain,pred_independent,pred_correlated,pred_39deg,pred_perfectbit");
            var u=out("stop","time_us,conventional,dynamic,gain")){
            for(int t:data.get("single").keySet()){
                double p=data.get("single").get(t),a=data.get("adaptive").get(t);
                double independent=2*p-p*p;
                w.printf(Locale.ROOT,"%d,%.7f,%.7f,%.7f,%.7f,%.9f,%.9f,%.9f,%.9f%n",t,p,a,data.get("fidelity").get(t),
                        a-p,independent,independent-p*p*s1*s2,independent-p*p*s1*sin(toRadians(39)),2*p-2*p*p);
            }
            for(int t:data.get("dynamic").keySet()){
                double f=data.get("conventional").get(t),g=data.get("dynamic").get(t);
                u.printf(Locale.ROOT,"%d,%.7f,%.7f,%.7f%n",t,f,g,g-f);
            }
        }
    }
    public static void run()throws Exception{
        Files.createDirectories(Path.of("results"));
        weak();feedback();
    }
    public static void main(String[] args)throws Exception{run();}
}
