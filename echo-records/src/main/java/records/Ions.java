package records;

import java.io.IOException;
import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import static java.lang.Math.*;

/** Monz et al. (2011): waiting-time data, relative phase errors and two encodings. */
public final class Ions {
    private static List<double[]> input(String id, int count) throws IOException {
        List<double[]> rows = Files.readAllLines(Path.of("data", "ions_"+id+".csv")).stream()
            .skip(1).map(s -> Arrays.stream(s.split(",")).mapToDouble(Double::parseDouble).toArray()).toList();
        if (rows.size()!=count) throw new IOException(id);
        return rows;
    }
    private static PrintWriter output(String name, String header) throws IOException {
        var out=new PrintWriter(Files.newBufferedWriter(Path.of("results", "ions_"+name+".csv")));
        out.println(header);
        return out;
    }
    private record Fit(double p, double jump, int cut, double ss) {
        double evaluate(double n) { return p*log(n) + (n>=cut ? jump : 0); }
    }
    private enum Model { linear, quadratic, smooth, linear_jump, quadratic_jump, smooth_jump }
    // y = log(epsilon_N/epsilon_1), x = log(N). Allow a nonnegative step in y.
    private static Fit fit(List<double[]> rows, Model model, int omit, boolean weighted) {
        boolean free = model.name().startsWith("smooth");
        boolean jump = model.name().endsWith("_jump");
        double p0 = model.name().startsWith("linear") ? 1 : 2;
        Fit best=null;
        // When the training set has a gap, choose the smallest observed N above it.
        for (double[] at:rows) {
            int k=(int)at[0];
            if(k==omit) continue;
            double xx=0,xd=0,dd=0,xy=0,dy=0;
            for(double[] r:rows) if(r[0]!=omit) {
                double x=log(r[0]),y=log(r[1]),d=r[0]>=k ? 1:0;
                double w=weighted ? pow(r[1]/r[2],2):1;
                xx+=w*x*x; xd+=w*x*d; dd+=w*d*d; xy+=w*x*y; dy+=w*d*y;
            }
            double p=free ? xy/xx : p0;
            double z=jump ? max(0,(dy-p*xd)/(dd-(free ? xd*xd/xx:0))) : 0;
            if(free) p=(xy-z*xd)/xx;
            if(p<0) { p=0; z=max(0,dy/dd); }
            double ss=0;
            for (double[] r:rows) if(r[0]!=omit) {
                double res=log(r[1])-p*log(r[0])-(r[0]>=k ? z:0);
                ss+=res*res*(weighted?pow(r[1]/r[2],2):1);
            }
            if(best==null || ss<best.ss) best=new Fit(p,z,z>0 ? k:0,ss);
            if(!jump) break;
        }
        return Objects.requireNonNull(best);
    }
    private static void scaling() throws IOException {
        // N=1 is a definition, never an independent data point.
        var rows=input("ratio",6).subList(1,6);
        try (var out=output("models","weighting,model,exponent,step_first_N,step_factor,log_RMSE,log_CV_RMSE");
             var cv=output("cv","weighting,model,omitted_N,observed_ratio,prediction,exponent,step_first_N,step_factor")) {
            for(boolean w:new boolean[]{false,true}) for(Model m:Model.values()){
                Fit base=fit(rows,m,-1,w);
                String weight=w?"inverse_log_bar2":"uniform";
                double test=0,train=0;
                for(double[] r:rows) {
                    int n=(int)r[0];
                    Fit f=fit(rows,m,n,w);
                    test+=pow(log(r[1])-f.evaluate(n),2);
                    train+=pow(log(r[1])-base.evaluate(n),2);
                    cv.printf("%s,%s,%d,%.6f,%.8f,%.8f,%d,%.8f\n",
                        weight,m,n,r[1],exp(f.evaluate(n)),f.p,f.cut,exp(f.jump));
                }
                out.printf("%s,%s,%.8f,%d,%.8f,%.8f,%.8f\n",weight,m,base.p,base.cut,
                    exp(base.jump),sqrt(train/rows.size()),sqrt(test/rows.size()));
            }
        }
    }
    // Pool adjacent increasing blocks to estimate a decreasing profile.
    private static double[] decreasing(double[] c) {
        double[] mean=new double[c.length];
        int[] size=new int[c.length];
        int b=0;
        for(double v:c) {
            size[b]=1; mean[b++]=v;
            while(b>1 && mean[b-2]<mean[b-1]) {
                int i=b-2;
                mean[i]=(mean[i]*size[i]+mean[i+1]*size[i+1])/(size[i]+size[i+1]);
                size[i]+=size[i+1];
                b--;
            }
        }
        double[] out=new double[c.length];
        int j=0;
        for(int i=0;i<b;i++) for(int h=0;h<size[i];h++) out[j++]=mean[i];
        return out;
    }
    private static void time() throws IOException {
        var decay=input("decay",64);
        try(var curves=output("curves","ions,ms,C,C0,relative,pool_relative");
            var times=output("times","ions,target_C_over_C0,C0,lower_sample_ms,upper_sample_ms,interpolated_ms")) {
            for(int n:new int[]{1,2,3,4,6}) {
                var rows=decay.stream().filter(a->a[0]==n).toList();
                double c0=n==1?1:rows.get(0)[2];
                if(n>1 && rows.get(0)[1]!=0) throw new IllegalArgumentException();
                double[] raw=rows.stream().mapToDouble(r->r[2]/c0).toArray();
                double[] pooled=decreasing(raw);
                for(int i=0;i<raw.length;i++)
                    curves.printf("%d,%.2f,%.6f,%.6f,%.8f,%.8f\n",n,rows.get(i)[1],rows.get(i)[2],c0,raw[i],pooled[i]);
                for(double f:new double[]{.8,2./3,.5}) {
                    int j=0;
                    while(j<raw.length && pooled[j]>f) j++;
                    times.printf("%d,%.8f,%.6f,",n,f,c0);
                    if(j==0 || j==raw.length) { times.println(",,"); continue; }
                    double l=rows.get(j-1)[1],r=rows.get(j)[1];
                    double t=l+(r-l)*(pooled[j-1]-f)/(pooled[j-1]-pooled[j]);
                    times.printf("%.2f,%.2f,%.8f\n",l,r,t);
                }
            }
        }
    }
    private static void code() throws IOException {
        try(var out=output("preparation","ions,P,C,F_table,F_calc,C_over_P,one_minus_P")) {
            for(double[] r:input("table",9)) {
                double f=(r[1]+r[3])/2;
                if(abs(f-r[5])>.001)throw new IllegalArgumentException();
                out.printf("%.0f,%.4f,%.4f,%.4f,%.6f,%.8f,%.8f\n",r[0],r[1],r[3],r[5],f,r[3]/r[1],1-r[1]);
            }
        }
        var code=input("code",1).get(0);
        var rows=input("decay",64).stream().filter(t->t[0]==6).toList();
        double c=rows.get(rows.size()-1)[2]/rows.get(0)[2],t=rows.get(rows.size()-1)[1];
        try(var out=output("encoding","bar_offset,T8_ms,lifetime_over_four_ms,rate8_max_per_s,per_record_max_per_s,N6_time_ms,N6_relative,N6_universal_survival_min,max_fraction_log_loss")) {
            for(int i:new int[]{-2,-1,0,1,2}) {
                double T=code[1]+i*code[2];
                out.printf("%d,%.0f,%.3f,%.8f,%.8f,%.3f,%.8f,%.8f,%.8f\n",
                    i,T,code[3]/4,1000/T,1000/T/(code[0]-1),t,c,exp(-t/T),t/T/(-log(c)));
            }
        }
    }
    public static void main(String[] args) throws IOException {
        Locale.setDefault(Locale.ROOT);
        Files.createDirectories(Path.of("results"));
        scaling();
        time();
        code();
    }
}
