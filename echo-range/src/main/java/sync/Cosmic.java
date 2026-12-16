package sync;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;

/** Coincidences on two independent devices. The inputs are published aggregate data. */
public final class Cosmic {
    private static List<double[]> rows(String id) throws IOException {
        return Files.readAllLines(Path.of("data/cosmic_"+id+".csv")).stream().skip(1)
            .map(l->Arrays.stream(l.split(",")).mapToDouble(Double::parseDouble).toArray()).toList();
    }
    private static PrintWriter out(String name,String header) throws IOException {
        var w=new PrintWriter(Files.newBufferedWriter(Path.of("results/cosmic_"+name+".csv")));
        w.println(header);return w;
    }
    private static int count(double v,double tol){
        int c=(int)round(v);
        if(abs(c-v)>tol) throw new IllegalArgumentException("Non-integer "+v);
        return c;
    }
    static double logC(int n,int k){
        double z=0;
        for(int i=1;i<=min(k,n-k);i++)z+=log((n-i+1.)/i);
        return z;
    }
    static double fisher(int total,int tagged,int wide,int both){
        double z=0;
        for(int j=both;j<=min(tagged,wide);j++)
            z+=exp(logC(wide,j)+logC(total-wide,tagged-j)-logC(total,tagged));
        return min(1,z);
    }
    static double binomial(int n,int k,double p){
        double z=0;
        for(int j=k;j<=n;j++)z+=exp(logC(n,j)+j*log(p)+(n-j)*log1p(-p));
        return z;
    }
    private static void timing() throws IOException {
        var data=rows("timing");
        int[] h=new int[41];
        try(var w=out("timing","cycle,observed,residual_counts")){
            for(double[] r:data){
                double z=100*(r[1]-r[3])/(r[1]-r[2]);int n=count(z,.01);
                h[(int)r[0]+20]=n;
                w.printf("%.0f,%d,%.8f%n",r[0],n,z-n);
            }
        }
        try(var w=out("windows","half_width,first_side,central,left,right,expected_flat,ratio,tail_flat,expected_nearest,tail_nearest")){
            double rate=14403488/(266.531*3600),cycle=15.3e-6;
            for(int a:new int[]{0,1,2,3})for(int b:new int[]{5,8,11}){
                int k=0,l=0,r=0;
                for(int i=-20;i<=20;i++){
                    if(abs(i)<=a)k+=h[i+20];
                    if(i<=-b)l+=h[i+20];
                    if(i>=b)r+=h[i+20];
                }
                double flat=(2*a+1.)/(2*(21-b));
                double nearest=-expm1(-2*rate*(a+.5)*cycle)/
                    (exp(-2*rate*(b-.5)*cycle)-exp(-2*rate*20.5*cycle));
                w.printf("%d,%d,%d,%d,%d,%.8f,%.8f,%.9g,%.8f,%.9g%n",a,b,k,l,r,(l+r)*flat,
                    k/((l+r)*flat),binomial(k+l+r,k,flat/(1+flat)),(l+r)*nearest,binomial(k+l+r,k,nearest/(1+nearest)));
            }
        }
        // Independent cross-check using a coarser published vector plot. Do not pool overlapping samples.
        try(var w=out("audit","cycle,fig3,fig12_if_available,difference")){
            for(double[] r:rows("audit")){
                int i=(int)r[0],v=count(200*(r[1]-r[3])/(r[1]-r[2]),.1);
                w.printf("%d,%d,",i,v);
                if(abs(i)<=19){
                    int k=h[19+i]+h[20+i]+h[21+i];
                    w.printf("%d,%d%n",k,v-k);
                }else w.println("NA,NA");
            }
        }
    }
    private static void extent()throws IOException{
        int total=0,tag=0;int[] n=new int[11],m=new int[11];
        try(var w=out("extent","qubits,all,tagged,untagged,total_residual,tag_residual,whisker_minus_sqrt")){
            for(double[] r:rows("extent")){
                int i=(int)r[0];double scale=800/(r[1]-r[2]);
                double a=(r[1]-r[3])*scale,b=(r[1]-r[4])*scale*.133;
                n[i]=count(a,.015);m[i]=count(b,.003);total+=n[i];tag+=m[i];
                double diff=(r[6]-r[5])*scale/2-sqrt(n[i]);
                if(abs(diff)>.03)throw new IllegalStateException();
                w.printf("%d,%d,%d,%d,%.8f,%.8f,%.8f%n",i,n[i],m[i],n[i]-m[i],a-n[i],b-m[i],diff);
            }
        }
        try(var w=out("thresholds","min_qubits,retagged,tagged_hit,tagged,untagged_hit,untagged,risk_ratio,one_tailed,adjusted_9")){
            int wide=0,both=0;
            for(int i=10;i>=2;i--){
                wide+=n[i];both+=m[i];
                for(int j:new int[]{0,4,7,12,15,20}){
                    int a=both-j,b=tag-j,c=wide-a,d=total-b;
                    double p=fisher(total,b,wide,a);
                    w.printf("%d,%d,%d,%d,%d,%d,%.9f,%.10g,%.10g%n",i,j,a,b,c,d,(double)a*d/b/c,p,min(1,9*p));
                }
            }
        }
    }
    record Range(double lo,double hi){}
    record Spot(int pair,Range x,Range y){}
    static List<Spot> spots(double margin)throws IOException{
        List<Spot> list=new ArrayList<>();
        for(var r:rows("spots")){
            int p=(int)r[0];
            double x0=switch(p/10){case 1->455;case 2->1656;default->2858;};
            double y0=switch(p%10){case 2->1200;case 3->2380;default->3559;};
            double sx=.4/(p/10==1?904:905),sy=.4/937;
            list.add(new Spot(p,new Range(.1+(r[1]-x0)*sx-margin,.1+(r[2]-x0)*sx+margin),
              new Range(.1+(y0-r[4])*sy-margin,.1+(y0-r[3])*sy+margin)));
        }
        return list;
    }
    static Range common(Range a,Range b,Range c){
        return new Range(max(a.lo,max(b.lo,c.lo)),min(a.hi,min(b.hi,c.hi)));
    }
    static List<Spot> forPair(List<Spot> all,int id){return all.stream().filter(s->s.pair==id).toList();}
    static void shield() throws IOException {
        try(var w=out("shield","mode,pair,um,observed_mHz,upper_only,independent_mHz,excess_mHz_if_measured,expected_detected_accidentals")){
            for(String s:Files.readAllLines(Path.of("data/cosmic_shield.csv")).subList(1,13)){
                String[] t=s.split(",");
                double T=3600*Double.parseDouble(t[1]),r=Double.parseDouble(t[8]);
                double p=(88-44*44/T)*Double.parseDouble(t[4])*Double.parseDouble(t[5])/1000;
                double d=p*T/1000*Double.parseDouble(t[6])*Double.parseDouble(t[7]);
                w.printf("%s,%s,%s,%.4f,%s,%.8f,%s,%.8f%n",t[0],t[2],t[3],r,t[9],p,
                     t[9].equals("0")?String.format(Locale.ROOT,"%.8f",r-p):"NA",d);
            }
        }
        try(var w=out("compatibility","margin_e,tuples,q1_lo,q1_hi,q2_lo,q2_hi,q3_lo,q3_hi,q4_lo,q4_hi")){
            for(double delta:new double[]{0,.001,.003,.005,.010,.015,.020}){
                var s=spots(delta);
                var ab=forPair(s,12);var ac=forPair(s,13);var ad=forPair(s,14);
                var bc=forPair(s,23);var bd=forPair(s,24);var cd=forPair(s,34);
                int hits=0;
                Range[] last=null;
                for(Spot a:ab)for(Spot b:ac)for(Spot c:ad)for(Spot d:bc)for(Spot e:bd)for(Spot f:cd){
                    Range[] u={common(a.x,b.x,c.x),common(a.y,d.x,e.x),common(b.y,d.y,f.x),common(c.y,e.y,f.y)};
                    if(Arrays.stream(u).allMatch(g->g.hi>=g.lo)){hits++;last=u;}
                }
                w.printf("%.3f,%d",delta,hits);
                if(hits==1)for(var g:last)w.printf(",%.8f,%.8f",g.lo,g.hi);
                else w.print(",NA,NA,NA,NA,NA,NA,NA,NA");
                w.println();
            }
        }
    }
    public static void run()throws IOException{
        Locale.setDefault(Locale.ROOT);Files.createDirectories(Path.of("results"));
        timing();extent();shield();
    }
    public static void main(String[] args)throws IOException{run();}
}
