package meter;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;

/** Matched-duration RB. The dephasing parameter is an equivalent channel, not identified. */
public final class Ibm {
    static final int[] N={0,1,2,3,4,5,7,11,15,22,33,48,70,103,150};
    static final int S=40960;
    record Unit(int config,int ancilla,int qubit) {
        String csv(){return config+","+ancilla+","+qubit;}
    }
    static class Curve {
        double reported,se;
        int size;
        double[] p=new double[15];
        void add(String[] r){
            if(N[size]!=Integer.parseInt(r[5]))throw new IllegalArgumentException();
            double v=Double.parseDouble(r[6])*S;
            if(abs(v-rint(v))>.023)throw new IllegalArgumentException("grid mismatch");
            p[size++]=rint(v)/S;
            reported=Double.parseDouble(r[7]);se=Double.parseDouble(r[8]);
        }
    }
    record Fit(double a,double rate,double b,double rss){
        double epc(){return -.5*expm1(-rate);}
        double predict(int n){return b+a*exp(-n*rate);}
    }
    static Fit fixedRate(double[] y,double r,boolean half,int omit){
        double sx=0,sy=0,xx=0,xy=0,count=0;
        for(int i=0;i<N.length;i++)if(i!=omit){
            double x=exp(-r*N[i]);
            count++;sx+=x;sy+=y[i];xx+=x*x;xy+=x*y[i];
        }
        double b=half?.5:(sy*xx-sx*xy)/(count*xx-sx*sx);
        b=max(0,min(1,b));double a=max(0,min(1,(xy-b*sx)/xx));
        double rss=0;
        for(int i=0;i<N.length;i++)if(i!=omit)rss+=pow(y[i]-b-a*exp(-r*N[i]),2);
        return new Fit(a,r,b,rss);
    }
    static Fit fit(Curve c,boolean half,int omit){
        if(c.size!=N.length)throw new IllegalArgumentException();
        double lo=1e-6,hi=.5;
        for(int j=0;j<85;j++){
            double t=(hi-lo)/3;
            if(fixedRate(c.p,lo+t,half,omit).rss<fixedRate(c.p,hi-t,half,omit).rss)hi-=t;
            else lo+=t;
        }
        return fixedRate(c.p,(lo+hi)/2,half,omit);
    }
    static double lambda(Fit read,Fit idle){return -1.5*expm1(idle.rate-read.rate);}
    static double lower(double v,int blocks){
        // Independent bounded sequence means; no independence between qubits or lengths required.
        double l=0,h=v;
        for(int j=0;j<70;j++){
            double x=(l+h)/2;
            double kl=v*log(v/x)+(1-v)*log((1-v)/(1-x));
            if(blocks*kl>log(24*14/.05))l=x;else h=x;
        }
        return l;
    }
    static double bound(double low,int n,double b){
        if(n==0||low<=.5+b)return 1;
        return min(1.,1.5*(1.-pow(2*(low-.5-b),1./n)));
    }
    static PrintWriter out(String path,String header)throws IOException{
        var w=new PrintWriter(Files.newBufferedWriter(Path.of("results/ibm_"+path+".csv")));
        w.println(header);return w;
    }
    static double med(double[] v){
        var a=v.clone();Arrays.sort(a);return .5*(a[a.length/2]+a[(a.length-1)/2]);
    }
    public static void run()throws IOException{
        var units=new LinkedHashMap<Unit,Map<String,Curve>>();
        var rows=Files.readAllLines(Path.of("data/ibm.csv"));
        if(rows.size()!=1531)throw new IllegalArgumentException();
        for(String row:rows.subList(1,rows.size())){
            var r=row.split(",");
            var u=new Unit(Integer.parseInt(r[0]),Integer.parseInt(r[1]),Integer.parseInt(r[3]));
            units.computeIfAbsent(u,k->new HashMap<>()).computeIfAbsent(r[4],k->new Curve()).add(r);
        }
        var repeats=new TreeMap<Integer,List<double[]>>();
        var s=new double[15][24];var delta=new double[15][24];int cnt=0;
        try(var counts=out("grid","config,ancilla,qubit,N,read_zeros,idle_zeros,repeat_zeros");
            var paired=out("paired","config,ancilla,qubit,N,read,idle,repeat,read_minus_idle_pp,full_ideal,simul_low,lambda_upper,lambda_upper_bias02");
            var coeff=out("fit","config,ancilla,qubit,mode,A,B,alpha,epc,legend_epc,legend_se,epc_B05,rmse");
            var effect=out("effects","config,ancilla,qubit,lambda_eq,lambda_B05,omit_min,omit_max,delta33_pp,delta48_pp");
            var same=out("repeated","qubit,ancilla1,ancilla2,eq1,eq2,delta33_1_pp,delta33_2_pp");
            var stat=out("lengths","N,min_read,median_read,max_read,median_read_minus_idle_pp,full_ideal,configurations")){
            for(var e:units.entrySet()){
                Unit u=e.getKey(); Map<String,Curve> map=e.getValue();
                Curve m=map.get("read"),d=map.get("idle"),rep=map.get("repeat");
                for(int j=0;j<N.length;j++){
                    counts.printf("%s,%d,%.0f,%.0f,%.0f%n",u.csv(),N[j],S*m.p[j],S*d.p[j],S*rep.p[j]);
                }
                if(u.ancilla==u.qubit)continue;
                for(int j=0;j<N.length;j++){
                    double v=m.p[j],low=lower(v,40);
                    s[j][cnt]=v;delta[j][cnt]=100*(v-d.p[j]);
                    paired.printf("%s,%d,%.10f,%.10f,%.10f,%.9f,%.10f,%.10f,%.10f,%.10f%n",
                        u.csv(),N[j],v,d.p[j],rep.p[j],delta[j][cnt],.5+.5*pow(1./3,N[j]),low,bound(low,N[j],0),bound(low,N[j],.02));
                }
                cnt++;
                for(String mode:List.of("read","idle")){
                    Curve c=map.get(mode);Fit f=fit(c,false,-1);
                    coeff.printf("%s,%s,%.10f,%.10f,%.10f,%.10f,%.9g,%.9g,%.10f,%.10f%n",
                        u.csv(),mode,f.a,f.b,exp(-f.rate),f.epc(),c.reported,c.se,fit(c,true,-1).epc(),sqrt(f.rss/15));
                }
                double eq=lambda(fit(m,false,-1),fit(d,false,-1)),lo=1,hi=-1;
                for(int j=0;j<15;j++){
                    double z=lambda(fit(m,false,j),fit(d,false,j));
                    lo=min(lo,z);hi=max(hi,z);
                }
                double d33=100*(m.p[10]-d.p[10]);
                repeats.computeIfAbsent(u.qubit,k->new ArrayList<>()).add(new double[]{u.ancilla,eq,d33});
                effect.printf("%s,%.10f,%.10f,%.10f,%.10f,%.9f,%.9f%n",
                    u.csv(),eq,lambda(fit(m,true,-1),fit(d,true,-1)),lo,hi,d33,100*(m.p[11]-d.p[11]));
            }
            if(cnt!=24 || repeats.size()!=13)throw new IllegalStateException();
            for(var entry:repeats.entrySet())if(entry.getValue().size()==2){
                var a=entry.getValue().get(0);var b=entry.getValue().get(1);
                same.printf("%d,%.0f,%.0f,%.10f,%.10f,%.9f,%.9f%n",entry.getKey(),a[0],b[0],a[1],b[1],a[2],b[2]);
            }
            // Sensitivity if the 40 sequences form independent, equally sized clusters.
            try(var stress=out("blocks","independent_blocks,sequences_per_block,bias,lambda_upper,N,maximum_at_N")){
                for(int blocks:new int[]{40,20,10,8,5,4,2,1}){
                    for(double bias:new double[]{0,.02,.05,.1}){
                        double best=1, v=0;
                        int steps=0;
                        for(int j=1;j<15;j++){
                            double max=Arrays.stream(s[j]).max().orElseThrow();
                            double u=bound(lower(max,blocks),N[j],bias);
                            if(u<best){best=u;steps=N[j];v=max;}
                        }
                        stress.printf("%d,%d,%.2f,%.10f,%d,%.10f%n",blocks,40/blocks,bias,best,steps,v);
                    }
                }
            }
            for(int j=0;j<15;j++){
                double[] y=s[j];Arrays.sort(y);
                stat.printf("%d,%.10f,%.10f,%.10f,%.9f,%.10f,%d%n",
                    N[j],y[0],med(y),y[23],med(delta[j]),.5+.5*pow(1./3,N[j]),cnt);
            }
        }
    }
    public static void main(String[] args)throws IOException{Locale.setDefault(Locale.ROOT);run();}
}
