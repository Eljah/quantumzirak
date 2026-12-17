package ramsey;

import java.io.IOException;
import java.io.PrintWriter;
import java.nio.file.*;
import java.util.*;
import java.util.function.DoubleUnaryOperator;

/** Audit the published theoretical fluorescence curve in supplementary figure S1. */
public final class Curve {
    // Combined weights of |m|=1/2,3/2,5/2,7/2. A common m^2=1/4 phase cancels.
    private static final int[] W={9,15,5,35}, Q={0,2,6,12};
    private static final double T=1.15, C=.77;
    private record Point(boolean slope,double k,double y){}
    private record Model(double t,double a,double b){
        double at(boolean d,double k){return a*response(k,t,d)+(d?0:b);}
    }
    private static double response(double k,double t,boolean derivative) {
        double result=0;
        for(int j=0;j<W.length;j++){
            if(!derivative) result+=W[j]*W[j];
            for(int i=0;i<j;i++){
                double v=(Q[j]-Q[i])*t;
                double g=derivative?-v*StrictMath.sin(v*k):StrictMath.cos(v*k);
                result+=2*W[j]*W[i]*g;
            }
        }
        return result/4096;
    }
    private enum Select {
        POP,SLOPE,BOTH;
        double weight(boolean d){
            if(this==POP && d || this==SLOPE && !d)return 0;
            return d?1./64:1;
        }
    }
    // Variable projection: fit the two linear parameters exactly at a given duration.
    private static Model linear(List<Point> rows, Select mask,double t){
        double xx=0,xy=0,x=0,y=0,n=0;
        for(Point p:rows){
            double z=response(p.k,t,p.slope),w=mask.weight(p.slope);
            xx+=w*z*z; xy+=w*z*p.y;
            if(!p.slope){x+=w*z;y+=w*p.y;n+=w;}
        }
        if(n==0)return new Model(t,xy/xx,0);
        double a=(n*xy-x*y)/(n*xx-x*x);
        return new Model(t,a,(y-x*a)/n);
    }
    private static double loss(List<Point> rows,Select mask,Model model){
        double u=0;
        for(Point p:rows){
            double d=model.at(p.slope,p.k)-p.y;
            u+=mask.weight(p.slope)*d*d;
        }
        return u;
    }
    // Bracket by a scan, then refine the best cell.
    private static double minimize(double lo,double hi,DoubleUnaryOperator f){
        double step=(hi-lo)/120, best=lo, score=f.applyAsDouble(lo);
        for(int i=1;i<=120;i++){
            double x=lo+i*step,v=f.applyAsDouble(x);
            if(v<score){score=v;best=x;}
        }
        double a=Math.max(lo,best-step),b=Math.min(hi,best+step);
        for(int j=0;j<65;j++){
            double x=(2*a+b)/3,y=(a+2*b)/3;
            if(f.applyAsDouble(x)<f.applyAsDouble(y)) b=y;
            else a=x;
        }
        return (a+b)/2;
    }
    private static Model fit(List<Point> rows,Select mode){
        double t=minimize(1,1.3,q->loss(rows,mode,linear(rows,mode,q)));
        return linear(rows,mode,t);
    }
    private static void report(PrintWriter out,List<Point> rows,String tag,Model m){
        double kMin=minimize(0,.5,x->m.at(false,x));
        double hi=m.at(false,0),lo=m.at(false,kMin);
        int np=0,nd=0;double pp=0,dd=0,ep=0,ed=0;
        for(Point r:rows){
            double e=Math.abs(m.at(r.slope,r.k)-r.y);
            if(r.slope){nd++; dd+=e*e;ed=Math.max(ed,e);}
            else{np++;pp+=e*e;ep=Math.max(ep,e);}
        }
        out.printf(Locale.ROOT,"%s,%.11f,%.11f,%.11f,%.11f,%.11f,%.11f,%.11f,%.11f,%.11f,%.11f,%.11f,%.11f,%.11f%n",
                tag,m.t,m.a,m.b,m.at(false,.13),m.at(true,.13),kMin,lo,hi,(hi-lo)/(hi+lo),
                StrictMath.sqrt(pp/np),StrictMath.sqrt(dd/nd),ep,ed);
    }
    public static void run()throws IOException{
        List<Point> rows=new ArrayList<>();
        List<String> lines=Files.readAllLines(Path.of("data/curve_graph.csv"));
        if(lines.size()!=790)throw new IOException("Unexpected size of Fig. S1");
        for(String line:lines.subList(1,lines.size())){
            String[] s=line.split(",");
            rows.add(new Point(s[0].equals("d"),Double.parseDouble(s[4]),Double.parseDouble(s[5])));
        }
        if(rows.stream().filter(Point::slope).count()!=355) throw new IOException("Fig. S1");
        Files.createDirectories(Path.of("results"));
        Model reference=new Model(T,C,0),both=fit(rows,Select.BOTH);
        double idealMin=response(minimize(0,.5,x->response(x,T,false)),T,false);
        double gain=C*(1-(1-C)/(1+C))/(1-idealMin);
        try(var out=new PrintWriter(Files.newBufferedWriter(Path.of("results/curve_fit.csv")))){
            out.println("model,T_s,gain,offset,P013,slope013_s,kappa_min_rad_s,Pmin,Pmax,visibility,rms_P,rms_D_s,max_error_P,max_error_D_s");
            report(out,rows,"efficiency",reference);
            report(out,rows,"fit_P",fit(rows,Select.POP));
            report(out,rows,"fit_D",fit(rows,Select.SLOPE));
            report(out,rows,"fit_PD",both);
            report(out,rows,"unit",new Model(T,1,0));
            report(out,rows,"phase_as_axis",new Model(1,C,0));
            report(out,rows,"elapsed",new Model(1.236265,C,0));
            report(out,rows,"balanced",new Model(T,C,(1-C)/2));
            report(out,rows,"literal_visibility",new Model(T,gain,C-gain));
        }
        try(var out=new PrintWriter(Files.newBufferedWriter(Path.of("results/curve_residuals.csv")))){
            out.println("panel,vertex,kappa_rad_s,published,efficiency,fit_PD,published_minus_efficiency");
            int p=0,d=0;
            for(Point r:rows){
                double value=reference.at(r.slope,r.k);
                out.printf(Locale.ROOT,"%s,%d,%.10f,%.10f,%.11f,%.11f,%.11f%n",r.slope?"d":"p",
                    r.slope?d++:p++,r.k,r.y,value,both.at(r.slope,r.k),r.y-value);
            }
        }
    }
    public static void main(String[] args)throws Exception{run();}
}
