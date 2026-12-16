package learn;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;

/** Offline report from archived conditional loss moments and validation logs. */
public final class Study {
    static List<String[]> load(String name) throws IOException {
        return Files.readAllLines(Path.of(name+".csv")).stream().skip(1).map(s->s.split(",",-1)).toList();
    }
    static PrintWriter output(String name,String header) throws IOException {
        var w=new PrintWriter(Files.newBufferedWriter(Path.of("results",name+".csv")));
        w.println(header); return w;
    }
    static int i(String[] row,int k){return Integer.parseInt(row[k]);}
    static double d(String[] row,int k){return Double.parseDouble(row[k]);}
    static void require(boolean ok,String msg){if(!ok) throw new IllegalArgumentException(msg);}
    record Key(int k,String m,int n){}
    record Moments(double mean,double se){
        static Moments read(String[] row,int total){
            double a=d(row,6),b=d(row,7),c=d(row,8),e=d(row,9);
            if(total==0)return new Moments(a,0.);
            require(total==128000 && b>=a*a-1e-12 && e>=c*c-1e-12,"Invalid second moment");
            return new Moments((a+c)/2,.5*sqrt(max(0,b-a*a+e-c*c)/(total/2-1)));
        }
    }
    static final Map<Key,Double> errors=new HashMap<>();
    static void scores()throws IOException{
        try(var w=output("accuracy","p,decoder,train,test,bayes_pct,conditional_pct,hit_pct,gap_pp,se_gap_pp")){
            for(var r:load("data/scores")){
                int k=i(r,0),n=i(r,2),t=i(r,3);
                var z=Moments.read(r,t);
                double opt=d(r,4);
                require((t==0)==(k==1) && z.mean>=-1e-12 && z.mean<=1,"Invalid loss");
                require(errors.put(new Key(k,r[1],n),z.mean)==null,"Duplicate decoder");
                w.printf("%.1f,%s,%d,%d,%.9f,%.9f,%.9f,%.9f,%.9f%n",k/10.,r[1],n,t,100*opt,100*(opt-z.mean),100*d(r,5),100*z.mean,100*z.se);
            }
        }
        try(var w=output("paired","p,before,n_before,after,n_after,test,gain_pp,se_gain_pp,lo95_pp,hi95_pp")){
            for(var r:load("data/pairs")){
                int k=i(r,0),t=i(r,5);
                var z=Moments.read(r,t);
                double diff=errors.get(new Key(k,r[1],i(r,2)))-errors.get(new Key(k,r[3],i(r,4)));
                require(abs(diff-z.mean)<1e-11,"Pair mismatch");
                w.printf("%.1f,%s,%s,%s,%s,%d,%.9f,%.9f,%.9f,%.9f%n",
                   k/10.,r[1],r[2],r[3],r[4],t,100*z.mean,100*z.se,100*(z.mean-1.96*z.se),100*(z.mean+1.96*z.se));
            }
        }
    }
    static void learning() throws IOException {
        try(var out=output("training","p,n,h,seed,max_epochs,epochs,best_epoch,val_correct,val_total,best_val_pct,decisions,ones");
            var stream=Files.list(Path.of("data"))){
            for(Path p:stream.filter(f->f.toString().endsWith(".bits")).sorted().toList()){
                String stem=p.toString().replace(".bits","");
                var rows=load(stem); var r=rows.get(0); var best=r;
                for(var row:rows)if(i(row,11)>i(best,11))best=row;
                byte[] dec=Files.readAllBytes(p);
                int ones=0;for(byte b:dec)ones+=Integer.bitCount(b&255);
                require(dec.length*8==(i(r,0)==1?1<<20:128000),"Bad decision array");
                require(errors.containsKey(new Key(i(r,0),"lstm"+r[2],i(r,1))),"Missing network");
                out.printf("%.1f,%s,%s,%s,%s,%d,%s,%s,%s,%.7f,%d,%d%n",i(r,0)/10.,r[1],r[2],r[3],r[5],rows.size(),best[9],best[11],best[12],100*d(best,11)/d(best,12),dec.length*8,ones);
            }
        }
    }
    // Signed charge reconstruction for all high-p masks of this circuit.
    static void totals()throws IOException{
        int cert=0;
        for(var r:load("results/cut_fixed"))if(i(r,1)==10 && i(r,0)>=50 && i(r,4)==0)cert++;
        require(cert==6,"Cannot complete the high-rate grid");
        var curves=new LinkedHashMap<String,double[]>();
        try(var out=output("combined","rule,n,gap10_pp,gap20_pp,gap30_pp,gap40_pp,bound_first3_pp,rms10_pp")){
            for(String m:List.of("linear","linear_cut","lstm128","lstm128_cut","known","uniform","erase","sep")){
                boolean net=m.startsWith("lstm"),trained=m.startsWith("linear")||net;
                double[] y=new double[8]; int start=net?4:0;
                for(int j=start;j<(trained?8:1);j++){
                    if(net && j!=4 && j!=7)continue;
                    int n=trained?4000<<j:0;
                    double[] g=new double[4];boolean ready=true;
                    for(int k=1;k<=4;k++){
                        String method=(net && k==4)?"linear_cut":k==1?m.replace("_cut",""):m;
                        var loss=errors.get(new Key(k,method,n));
                        if(loss==null){ready=false;break;}
                        g[k-1]=100*loss;
                    }
                    if(!ready)continue;
                    double b=g[0]*g[0]+g[1]*g[1]+g[2]*g[2];
                    double rms=sqrt((b+g[3]*g[3])/10);
                    y[j]=rms*rms/10000;
                    out.printf("%s,%d,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f%n",m,n,g[0],g[1],g[2],g[3],sqrt(b/10),rms);
                }
                if(m.startsWith("linear"))curves.put(m,y);
            }
        }
        try(var out=output("extrapolation","rule,fit,example_count,S_per_charge,A,p,c,forecast_pp,actual_pp,absolute_error_pp")){
            for(var entry:curves.entrySet()){
                double[] y=entry.getValue();for(double yi:y)require(yi>0,"Need all eight sample sizes");
                for(String mode:List.of("log","raw","floor")){
                    var model=Floor.model(new double[]{1,2,4,8,16},y,5,mode);
                    for(int k=5;k<8;k++){
                        double forecast=100*sqrt(model.eval(k)),truth=100*sqrt(y[k]);
                        out.printf("%s,%s,%d,%d,%.13g,%.13g,%.13g,%.9f,%.9f,%.9f%n",
                            entry.getKey(),mode,4000<<k,2500<<k,model.a(),model.p(),model.c(),forecast,truth,abs(forecast-truth));
                    }
                }
            }
        }
    }
    public static void main(String[] args)throws Exception{
        Locale.setDefault(Locale.ROOT);
        Files.createDirectories(Path.of("results"));
        Bench.run(); Cut.run(); Crossing.run();
        scores();learning();totals();Witness.run();
        System.out.println("Checked "+errors.size()+" decoder scores.");
    }
}
