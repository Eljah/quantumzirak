package decode;

import java.io.PrintWriter;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Locale;
import static java.lang.Math.*;

/** Google Quantum AI, arXiv 2303.04792v2 S14, S18 and Eq. S25.
 * Prediction of one classical measurement outcome in postprocessing.
 */
public final class Monitored {
    private static final List<String> RHO=List.of("0.3","0.5","0.7","1.0");
    private static final List<String> CHI=List.of("16","32","64","128","256","exact");
    private static final int[] BITS={0,11,23,35,47,59,69};
    private static final int FULL=6, REF=5;
    private static final double DELTA_PT=0.25;

    private static void check(boolean condition) {
        if(!condition)throw new IllegalArgumentException("S18 point or geometry");
    }
    private static double num(String s){return Double.parseDouble(s);}
    private static PrintWriter csv(String suffix) throws Exception {
        return new PrintWriter("results/monitored_"+suffix+".csv",StandardCharsets.UTF_8);
    }
    private static double info(double p){
        // 1 - binary entropy. Lower bound on I(z_P ; gate programme, record)
        // only under the additional condition of a balanced probe bit.
        return 1+(p*log(p)+(1-p)*log(1-p))/log(2);
    }
    public static void main(String[] args) throws Exception {
        Locale.setDefault(Locale.ROOT);
        Files.createDirectories(Path.of("results"));
        double[][][] p=new double[4][6][7];
        var data=Files.readAllLines(Path.of("data/monitored_s18.csv"));
        check(data.size()==169);
        double e=0;
        for(String row : data.subList(1,data.size())){
            var x=row.split(",");
            check(x.length==9);
            int g=RHO.indexOf(x[0]),c=CHI.indexOf(x[1]),r=Integer.parseInt(x[2]);
            int j=r/2;
            check(c>=0 && g>=0 && r%2==0 && j>=0 && j<=FULL
                && BITS[j]==Integer.parseInt(x[3]) && p[g][c][j]==0);
            double span=num(x[7])-num(x[6]);
            double zeta=num(x[8]);
            check(abs(span-65.59)<0.002 && abs(zeta-(num(x[7])-num(x[5]))/span)<5e-8);
            e=max(e,25*DELTA_PT/span); // absolute percentage point error per point
            p[g][c][j]=50+25*zeta;
        }
        try(var points=csv("accuracy");var summary=csv("summary");var diff=csv("contrasts")){
            points.println("rho,chi,radius,bits,accuracy_percent,gain_over_empty_pp,gap_to_exact_pp,balanced_fano_bits");
            summary.println("rho,chi,empty_percent,full_percent,gain_pp,best_radius,best_bits,best_percent,best_minus_full_pp,exact_gap_full_pp,exact_gap_after_empty_offset_pp");
            diff.println("rho,chi,from_radius,from_bits,full_minus_patch_pp,exact_full_minus_patch_pp,interaction_pp,interaction_low_pp,interaction_high_pp,break_even_per_point_pp");
            for(int g=0;g<RHO.size();g++){
                double[] ref=p[g][REF];
                for(int c=0;c<CHI.size();c++){
                    String key=RHO.get(g)+","+CHI.get(c);
                    double[] a=p[g][c];
                    int top=0;
                    for(int j=0;j<=FULL;j++){
                        check(a[j]>0 && a[j]<100);
                        if(a[j]>a[top])top=j;
                        points.printf("%s,%d,%d,%.8f,%.8f,%.8f,%.10f%n",key,2*j,BITS[j],a[j],a[j]-a[0],
                            ref[j]-a[j],info(a[j]*0.01));
                        if(c==REF || j==FULL)continue;
                        double delta=a[FULL]-a[j],ideal=ref[FULL]-ref[j],gap=ideal-delta;
                        diff.printf("%s,%d,%d,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f%n",key,2*j,BITS[j],
                            delta,ideal,gap,gap-4*e,gap+4*e,abs(gap)/4);
                    }
                    summary.printf("%s,%.8f,%.8f,%.8f,%d,%d,%.8f,%.8f,%.8f,%.8f%n",key,a[0],
                        a[FULL],a[FULL]-a[0],2*top,BITS[top],a[top],a[top]-a[FULL],
                        ref[FULL]-a[FULL],ref[FULL]-a[FULL]-ref[0]+a[0]);
                }
            }
        }
    }
}
