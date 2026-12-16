package scramble;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Scaled NMR echoes. All input coordinates come from the plotted symbols. */
public final class Many {
    record P(double x, double y) {}
    static double predict(double x, double r, double h) {
        double scale = x / Math.hypot(x,h);
        return Math.hypot(x, r*scale);
    }
    static double error(List<P> g, double h, double r, int skip) {
        double sum=0;
        for (int i=0; i<g.size(); i++) if (i!=skip) {
            P p=g.get(i);
            double e=p.y-predict(p.x,r,h);
            sum+=e*e;
        }
        return sum;
    }
    // Solve d(SSE)/d(r^2)=0. The derivative is monotone for positive y.
    static double fit(List<P> g, double h, int skip) {
        double a=0, b=1;
        for (int k=0;k<65;k++) {
            double r=(a+b)*.5, d=0;
            for (int i=0; i<g.size(); i++) if (i!=skip) {
                P p=g.get(i);
                d+= (1-p.y/predict(p.x,r,h))*p.x*p.x/(p.x*p.x+h*h);
            }
            if(d<0) a=r;
            else b=r;
        }
        return .5*(a+b);
    }
    static double interp(List<P> g,double x) {
        for (int i=1;i<g.size();i++) {
            P p=g.get(i-1), q=g.get(i);
            if (x>=p.x && x<=q.x)
                return p.y+(x-p.x)*(q.y-p.y)/(q.x-p.x);
        }
        throw new IllegalArgumentException("Out of support");
    }
    // extrema over independent ±5 pixel shifts of both coordinates
    // on the two bracketing points, when the bracket stays fixed.
    static double bound(List<P> g, double x, double dx, double dy, int s) {
        for(int i=1;i<g.size();i++){
            P p=g.get(i-1), q=g.get(i);
            if (p.x+dx<x && q.x-dx>x) {
                double extr=s>0?Double.NEGATIVE_INFINITY:Double.POSITIVE_INFINITY;
                for(int u:new int[]{-1,1}) for(int v:new int[]{-1,1}) {
                    double t=(x-p.x-u*dx)/(q.x+v*dx-p.x-u*dx);
                    double y=p.y+(q.y-p.y)*t+s*dy;
                    if(s*y>s*extr) extr=y;
                }
                return extr;
            }
        }
        throw new IllegalArgumentException("Movable bracket "+x);
    }
    static double half(List<P> g,int side) {
        for(int i=1;i<g.size();i++){
            P p=g.get(i-1), q=g.get(i);
            if(p.y>=.5 && q.y<.5)
                return side<0?p.x:side>0?q.x:p.x+(.5-p.y)*(q.x-p.x)/(q.y-p.y);
        }
        throw new IllegalArgumentException("Missing crossing");
    }
    static void signal() throws IOException {
        var groups=new TreeMap<String,List<P>>();
        for(String row:Files.readAllLines(Path.of("data/many_signal.csv"))){
            if(row.startsWith("series,"))continue;
            String[] f=row.split(",");
            groups.computeIfAbsent(f[0]+f[1],k->new ArrayList<>()).add(new P(Double.parseDouble(f[2]),Double.parseDouble(f[3])));
        }
        for(var g:groups.values())g.sort(Comparator.comparingDouble(P::x));
        try(var w=new PrintWriter("results/many_signal_stats.csv","UTF-8")){
            w.println("delta,t50_8P_ms,t50_16P_ms,t50_ratio,echo_8P_at_025ms,echo_16P_at_025ms,echo_gain,t50_8P_left,t50_8P_right,t50_16P_left,t50_16P_right");
            for(String k:groups.keySet()) if(k.startsWith("8P")){
                String d=k.substring(2);
                var u=groups.get(k);
                var v=groups.get("16P"+d);
                double p=interp(u,.25),q=interp(v,.25);
                w.printf("%s,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f%n",d,half(u,0),half(v,0),half(v,0)/half(u,0),p,q,q-p,half(u,-1),half(u,1),half(v,-1),half(v,1));
            }
        }
    }
    public static void main(String[] args) throws IOException {
        Locale.setDefault(Locale.ROOT);
        var groups=new LinkedHashMap<String,List<P>>();
        for (String line:Files.readAllLines(Path.of("data/many_points.csv"))){
            if(line.startsWith("series,"))continue;
            var f=line.split(",");
            groups.computeIfAbsent(f[0],k->new ArrayList<>())
                  .add(new P(Double.parseDouble(f[3]),Double.parseDouble(f[4])));
        }
        Files.createDirectories(Path.of("results"));
        signal();
        try (var m=new PrintWriter("results/many_match.csv","UTF-8");
             var a=new PrintWriter("results/many_fit.csv","UTF-8");
             var c=new PrintWriter("results/many_contrast.csv","UTF-8")){
            m.println("series,x,y,y_low_5px,y_high_5px,T3_over_T2,T3_over_Tsigma");
            a.println("series,n,xmin,xmax,h,R,rmse,loo_rmse,identity_rmse,max_gap_vs_h0_same_R");
            c.println("comparison,xmin,xmax,min_delta_y,max_delta_y,mean_delta_y");
            for(var entry:groups.entrySet()){
                String name=entry.getKey();
                var g=entry.getValue();
                boolean pulse=name.endsWith("P");
                double dx=5./(pulse?3662:3268),dy=5./(pulse?2347:2526);
                int n=g.size();
                for(double x:new double[]{.18,.20,.22,.24}){
                    double y=interp(g,x);
                    m.printf("%s,%.2f,%.8f,%.8f,%.8f,%.8f,%.8f%n",name,x,y,
                        bound(g,x,dx,dy,-1),bound(g,x,dx,dy,1),1/y,x/y);
                }
                double r0=fit(g,0,-1);
                for(double h:new double[]{0,.005,.01,.02,.05,.1}){
                    double r=fit(g,h,-1), loo=0, gap=0;
                    for(int i=0;i<n;i++){
                        P p=g.get(i);
                        double e=p.y-predict(p.x,fit(g,h,i),h);
                        loo+=e*e;
                        gap=Math.max(gap,predict(p.x,r0,0)-predict(p.x,r0,h));
                    }
                    a.printf("%s,%d,%.8f,%.8f,%.3f,%.8f,%.8f,%.8f,%.8f,%.8f%n",
                        name,n,g.get(0).x,g.get(n-1).x,h,r,Math.sqrt(error(g,h,r,-1)/n),
                        Math.sqrt(loo/n),Math.sqrt(error(g,0,0,-1)/n),gap);
                }
            }
            for(String pair:new String[]{"8P-16P","S2-S1"}){
                var f=pair.split("-");
                var u=groups.get(f[0]);
                var v=groups.get(f[1]);
                double left=Math.max(u.get(0).x,v.get(0).x);
                double right=Math.min(u.get(u.size()-1).x,v.get(v.size()-1).x);
                var knots=new TreeSet<Double>();
                for(var g:List.of(u,v))for(P p:g) if(p.x>=left && p.x<=right)knots.add(p.x);
                double min=1,max=-1,sum=0,last=left,prev=0;
                for(double x:knots) {
                    double d=interp(u,x)-interp(v,x);
                    min=Math.min(min,d);
                    max=Math.max(max,d);
                    sum+=(x-last)*(prev+d)*.5;
                    last=x;
                    prev=d;
                }
                c.printf("%s,%.8f,%.8f,%.8f,%.8f,%.8f%n",pair,left,right,min,max,sum/(right-left));
            }
        }
    }
}
