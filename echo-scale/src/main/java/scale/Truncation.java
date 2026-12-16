package scale;

import java.io.PrintWriter;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;
import static java.nio.charset.StandardCharsets.UTF_8;

/** S18, N=70. Minimum *tested* MPS cap for one-sided gaps to exact simulation.
 * Finite-grid compatibility is conditional on the interval interpolation model in TRUNCATION.md. */
public final class Truncation {
    static final int[] BITS={0,11,23,35,47,59,69};
    static final List<String> RHO=List.of("0.3","0.5","0.7","1.0");
    static final List<String> CHI=List.of("16","32","64","128","256","exact");
    static final int REF=5, FULL=6, LIMIT=3;
    static final double[] GAPS={0.5,0.75,1.0,1.25,1.5,2.0};
    static final String[] RULES={"raw","cap35","anchored","fixed69"};
    static final double EPS=1.e-12;

    static void check(boolean b){if(!b)throw new IllegalStateException("inconsistent S18");}
    static PrintWriter csv(String name,String head)throws Exception{
        var f=new PrintWriter("results/truncation_"+name+".csv",UTF_8);
        f.println(head);return f;
    }
    static String tag(int k){return k==REF?"NA":CHI.get(k);}
    static int minimum(double[] gap,double tol){
        for(int i=0;i<REF;i++) if(gap[i]<=tol)return i;
        return REF;
    }
    static double lg(double x){return log(x)/log(2);}
    static String num(double x){return Double.isFinite(x)?String.format(Locale.ROOT,"%.10f",x):"NA";}
    static int from(int j,String mode){return mode.equals("cap35")?min(j,LIMIT):j;}
    static int to(int j,String mode){return mode.equals("fixed69")?FULL:j;}
    static double gap(double[][] a,int k,int j,String mode){
        double d=a[REF][to(j,mode)]-a[k][from(j,mode)];
        return mode.equals("anchored")?d-(a[REF][0]-a[k][0]):d;
    }
    // For a candidate curve F=log2(C)=alpha+b*x, observed bins are L<F<=U.
    // k=0 gives only U=4. k=5 gives only L=8. A floor C>=1 never changes the bins.
    static void compatibility(PrintWriter out,String key,int[] k,boolean power){
        double[] x=new double[FULL+1];
        int left=0,right=0;
        for(int j=1;j<=FULL;j++){
            x[j]=power?lg(BITS[j]):BITS[j];
            if(k[j]==0)left++;
            if(k[j]==REF)right++;
        }
        // L_i - b*x_i < U_j - b*x_j for every pair with finite endpoints.
        double lo=0,hi=Double.POSITIVE_INFINITY;
        boolean zero=true;
        for(int i=1;i<=FULL;i++)if(k[i]>0)
            for(int j=1;j<=FULL;j++)if(k[j]<REF&&i!=j){
                double bound=(1.+k[j]-k[i])/(x[j]-x[i]);
                if(j<i)lo=max(lo,bound);else hi=min(hi,bound);
                if(1+k[j]-k[i]<=0)zero=false;
            }
        boolean compatible=hi-lo>EPS;
        double alpha=Double.NaN,b=Double.NaN;
        if(compatible){
            b=zero?0:(Double.isFinite(hi)?(hi+lo)/2:lo+0.01);
            double lower=Double.NEGATIVE_INFINITY,upper=Double.POSITIVE_INFINITY;
            for(int j=1;j<=FULL;j++){
                if(k[j]>0)lower=max(lower,3+k[j]-b*x[j]);
                if(k[j]<REF)upper=min(upper,4+k[j]-b*x[j]);
            }
            check(lower<upper);
            alpha=!Double.isFinite(lower)?upper:(!Double.isFinite(upper)?lower+0.25:(lower+upper)/2);
            for(int j=1;j<=FULL;j++){
                double logBudget=max(0,alpha+b*x[j]);
                check((k[j]==0||logBudget>3+k[j])&&(k[j]==REF||logBudget<=4+k[j]+EPS));
            }
        }
        out.printf("%s,%s,%d,%d,%b,%b,%s,%s,%s,%s%n",key,power?"power":"exp2",left,right,
            compatible,compatible&&zero,compatible?num(lo):"NA",compatible?(Double.isFinite(hi)?num(hi):"inf"):"NA",
            num(alpha),num(b));
    }
    public static void main(String[] args)throws Exception{
        Locale.setDefault(Locale.ROOT);
        Files.createDirectories(Path.of("results"));
        double[][][] all=new double[4][6][7];
        var lines=Files.readAllLines(Path.of("data/truncation_s18.csv"));
        check(lines.size()==169);
        double error=0;
        for(String line:lines.subList(1,lines.size())){
            var r=line.split(",");
            int g=RHO.indexOf(r[0]),k=CHI.indexOf(r[1]),rad=Integer.parseInt(r[2]),j=rad/2;
            check(g>=0&&k>=0&&rad==2*j&&j>=0&&j<=FULL&&Integer.parseInt(r[3])==BITS[j]&&all[g][k][j]==0);
            double z=Double.parseDouble(r[8]),y=Double.parseDouble(r[5]);
            double top=Double.parseDouble(r[6]),bottom=Double.parseDouble(r[7]);
            check(bottom>top&&abs((bottom-y)/(bottom-top)-z)<5e-8);
            error=max(error,25*0.25/(bottom-top));
            all[g][k][j]=50+25*z;
        }
        try(var points=csv("gaps","rho,bits,chi,reference_pct,mps_pct,gap_pp,change_to_next_chi_pp,cap35_bits,cap35_pct,cap35_gap_pp,anchored_gap_pp,fixed69_gap_pp,cap_gain_pp,cap_gain_low_pp,cap_gain_high_pp,raw_gap_low_pp,raw_gap_high_pp,cap35_gap_low_pp,cap35_gap_high_pp");
            var thresholds=csv("thresholds","rho,rule,tol_pp,bits,used_bits,best_gap_pp,chi_min,chi_favorable,chi_adverse,passes_then_fails,coin_within_tolerance");
            var models=csv("models","rho,rule,tol_pp,law,left_censored,right_censored,compatible,constant_ok,slope_inf,slope_sup,witness_alpha,witness_slope")){
            for(int g=0;g<4;g++){
                String rho=RHO.get(g);double[][] a=all[g];
                for(int j=1;j<=FULL;j++) for(int k=0;k<REF;k++){
                    int h=from(j,"cap35");
                    double gain=a[k][h]-a[k][j],radius=h==j?0:2*error;
                    double raw=gap(a,k,j,"raw"),cap=gap(a,k,j,"cap35");
                    points.printf("%s,%d,%s,%.8f,%.8f,%.8f,%s,%d,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f%n",
                        rho,BITS[j],tag(k),a[REF][j],a[k][j],gap(a,k,j,"raw"),
                        k+1<REF?num(a[k+1][j]-a[k][j]):"NA",BITS[h],a[k][h],gap(a,k,j,"cap35"),
                        gap(a,k,j,"anchored"),gap(a,k,j,"fixed69"),
                        gain,gain-radius,gain+radius,raw-2*error,raw+2*error,cap-2*error,cap+2*error);
                }
                for(String rule:RULES)for(double tol:GAPS){
                    String key=String.format(Locale.ROOT,"%s,%s,%.2f",rho,rule,tol);
                    int[] k=new int[FULL+1];
                    for(int j=1;j<=FULL;j++){
                        double[] d=new double[REF];
                        for(int c=0;c<REF;c++)d[c]=gap(a,c,j,rule);
                        k[j]=minimum(d,tol);
                        boolean reversal=false;
                        for(int c=k[j]+1;c<REF;c++)if(d[c]>tol)reversal=true;
                        double delta=(rule.equals("anchored")?4:2)*error;
                        thresholds.printf("%s,%d,%d,%.8f,%s,%s,%s,%b,%s%n",key,BITS[j],BITS[from(j,rule)],
                            Arrays.stream(d).min().orElseThrow(),tag(k[j]),tag(minimum(d,tol+delta)),
                            tag(minimum(d,tol-delta)),reversal,
                            rule.equals("anchored")?"NA":Boolean.toString(a[REF][to(j,rule)]-50<=tol));
                    }
                    compatibility(models,key,k,false);
                    compatibility(models,key,k,true);
                }
            }
        }
    }
}
