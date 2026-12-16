import java.nio.file.*;
import java.util.*;
import java.io.*;

public class Mixture {
    record Row(double p,double lo,double hi,double f,double fl,double fh) {
        Row(String[] s){this(d(s[2]),d(s[3]),d(s[4]),d(s[5]),d(s[6]),d(s[7]));}
    }
    static double d(String s){return Double.parseDouble(s);}
    static void check(boolean ok){if(!ok)throw new AssertionError();}
    static final double eps=1e-10;
    static List<String[]> read(String name)throws IOException{
        return Files.readAllLines(Path.of("data/hayden_"+name+".csv")).stream().skip(1).map(x->x.split(",")).toList();
    }
    static void fit(String name,List<Row> rows,PrintWriter out,PrintWriter model){
        double lo=0,hi=1;
        List<Double> knots=new ArrayList<>();
        for(int i=0;i<6;i+=2){
            Row a=rows.get(i),b=rows.get(i+1);
            lo=Math.max(lo,(a.lo+b.lo)/2);
            hi=Math.min(hi,(a.hi+b.hi)/2);
            knots.add((a.lo+b.hi)/2);
            knots.add((a.hi+b.lo)/2);
        }
        check(lo<=hi);
        knots.add(lo);knots.add(hi);
        double lower=1,yieldMin=1,bestP=0;
        double[] best=null;
        for(double p:knots){
            if(p<lo||p>hi)continue;
            double sum=0;
            double[] v=new double[3];
            for(int i=0;i<3;i++){
                Row a=rows.get(2*i),b=rows.get(2*i+1);
                double x=a.fl>b.fl?Math.max(a.lo,2*p-b.hi):Math.min(a.hi,2*p-b.lo);
                v[i]=x/p-1;
                sum+=x*a.fl+(2*p-x)*b.fl;
            }
            double bound=Math.max(0,sum/(2*p)-2);
            yieldMin=Math.min(yieldMin,p*bound);
            if(bound<lower){lower=bound;bestP=p;best=v;}
        }
        for(boolean center:new boolean[]{true,false}){
            double p=center?rows.stream().mapToDouble(Row::p).average().orElseThrow():bestP;
            double[] v=new double[3],c=new double[3],t=new double[3],w=new double[3];
            double sum=0,gap=0,norm=0;
            for(int i=0;i<3;i++){
                Row a=rows.get(2*i),b=rows.get(2*i+1);
                v[i]=center?(a.p-b.p)/(2*p):best[i];
                norm+=v[i]*v[i];
                double u=(2*(center?a.f:a.fl)-1)*(1+v[i]);
                double z=(2*(center?b.f:b.fl)-1)*(1-v[i]);
                c[i]=(u+z)/2;t[i]=(u-z)/2;
                sum+=c[i];gap+=Math.abs(t[i]-v[i]);
            }
            check(Math.sqrt(norm)<=1 && p*(1+Math.sqrt(norm))<=1);
            double q=Math.max(0,(sum+gap-1)/2);
            double slack=1-q;
            for(int i=0;i<3;i++){
                w[i]=Math.max(Math.abs(v[i]+c[i]-q)-t[i],Math.abs(v[i]-c[i]+q)+t[i]);
                slack-=w[i];
            }
            check(slack>=-eps);
            String mode=center?"adjusted":"edge";
            for(int i=0;i<3;i++){
                w[i]+=slack/3;
                model.println(name+","+mode+","+"ZYX".charAt(i)+","+p+","+q+","+w[i]+","+v[i]+","+t[i]+","+c[i]);
                for(int s:new int[]{1,-1}){
                    check(w[i]+s*t[i]+eps>=Math.abs(v[i]+s*(c[i]-q)));
                    Row r=rows.get(2*i+(1-s)/2);
                    double prob=p*(1+s*v[i]);
                    double correct=p*(1+c[i]+s*(t[i]+v[i]))/2;
                    check(prob>=r.lo-eps && prob<=r.hi+eps);
                    check(Math.abs(correct/prob-(center?r.f:r.fl))<eps);
                }
            }
            double witness=Math.max(0,(sum-1)/2);
            if(!center)check(Math.abs(witness-lower)<eps);
            out.println(name+","+mode+","+lo+","+hi+","+p+","+(0.5+sum/6)+","+witness+","+q+","+yieldMin);
        }
    }
    public static void main(String[] args)throws IOException{
        Map<String,List<Row>> groups=new TreeMap<>();
        for(String[] s:read("pairs")){
            var list=groups.computeIfAbsent(s[0],k->new ArrayList<>());
            check(s[1].equals(List.of("Z0","Z1","Y0","Y1","X0","X1").get(list.size())));
            list.add(new Row(s));
        }
        try(var out=new PrintWriter("bounds.csv");var model=new PrintWriter("models.csv")){
            out.println("route,mode,Pmin,Pmax,P,F,lower,constructive_upper,box_yield_lower");
            model.println("route,mode,axis,P,q,w,v,t,c");
            groups.forEach((k,g)->fit(k,g,out,model));
        }
        try(var out=new PrintWriter("sweep.csv")){
            out.println("series,parameter,P,F,lower,yield_lower,F_minus_threshold");
            for(var s:read("sweep")){
                double p=d(s[2]),n=d(s[4]),f=(1+n/(2*p))/3;
                double bound=Math.max(0,3*f-2);
                out.println(s[0]+","+s[1]+","+p+","+f+","+bound+","+p*bound+","+(f-2.0/3));
            }
        }
    }
}
