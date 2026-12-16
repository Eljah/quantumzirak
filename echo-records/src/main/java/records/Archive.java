package records;

import java.io.IOException;
import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Locale;
import static java.lang.Math.*;

/** Re-analysis of the experimental markers in Zhu et al., Figs. 3D and 4.
 * Bits, normalized overlaps (squared fidelities), and dimensionless observables.
 */
public final class Archive {
    private Archive() {}
    // Allow 10^-4 per digitized ordinate and per standard deviation.
    static final double PAD=1e-4;
    static final int SERIES=5;
    record Point(double chi, double sc, double discord, double sd) {
        double mi() {return chi+discord;}
        double floorAt(double factor) {return max(0, mi()-2*PAD-factor*(sc+sd+2*PAD));}
        double lo() {return floorAt((SERIES-1)/sqrt(SERIES));}
    }
    record Local(double o,double so,double mi,double si) {}
    static Point[][] points=new Point[4][11];
    static Local[] local=new Local[11];
    static double binary(double p) {
        if(p==0||p==1)return 0;
        return -(p*log(p)+(1-p)*log1p(-p))/log(2);
    }
    // Optimal success of any external observer, bounded via binary Fano.
    static double guess(double m) {
        if(m<=1)return 1;
        if(m>=2)return .5;
        double l=0,r=.5;
        for(int j=0;j<60;j++){
            double x=(l+r)*.5;
            if(binary(x)<m-1)l=x;else r=x;
        }
        return 1-l;
    }
    static void check(boolean ok){if(!ok)throw new IllegalArgumentException("Inconsistent Zhu input");}
    static PrintWriter csv(String file,String heading)throws IOException{
        var w=new PrintWriter(Files.newBufferedWriter(Path.of("results","archive_"+file+".csv")));
        w.println(heading);return w;
    }
    static void read()throws IOException{
        for(String name:new String[]{"zhu","local"}){
            var lines=Files.readAllLines(Path.of("data","archive_"+name+".csv"));
            boolean z=name.equals("zhu");
            check(lines.size()==(z?45:12));
            for(int j=1;j<lines.size();j++){
                var v=Arrays.stream(lines.get(j).split(",")).mapToDouble(Double::parseDouble).toArray();
                int t=(j-1)%11,m=(j-1)/11;
                check(v[z?1:0]==t&&Arrays.stream(v).allMatch(Double::isFinite));
                if(z){
                    check(v[0]==m+1&&v[3]>=0&&v[5]>=0);
                    points[m][t]=new Point(v[2],v[3],v[4],v[5]);
                }else local[t]=new Local(v[1],v[2],v[3],v[4]);
            }
        }
    }
    static void profile()throws IOException{
        try(var w=csv("profile","theta_over_pi,m,chi_bits,discord_bits,mi_bits,mi_increment,mi_sd_lower,mi_sd_upper,mi_each_run_lower,neg_cond_entropy_lower,bell_overlap_lower")){
            for(int t=0;t<=10;t++){
                double prev=0;
                for(int m=0;m<4;m++){
                    Point p=points[m][t];
                    double i=p.mi();
                    check(i<=2&&i>=0);
                    w.printf("%.1f,%d,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.8f,%.7f,%.8f\n",
                       t/10.,m+1,p.chi,p.discord,i,i-prev,abs(p.sc-p.sd),p.sc+p.sd,p.lo(),i-1,pow(2,i-2));
                    prev=i;
                }
            }
        }
    }
    static void bounds()throws IOException{
        try(var w=csv("bounds","theta_over_pi,case,mi4_lower,cond_entropy_upper,dephasing_entropy_gain_lower,bell_overlap_lower,external_mi_upper,external_guess_upper")){
            for(int t=0;t<=10;t++){
                var f=points[3][t];
                for(String label:new String[]{"reported_mean","each_of_five","each_population","each_minus_0.1_bits"}){
                    double i=switch(label){case "reported_mean" -> f.mi();case "each_of_five" -> f.lo();case "each_population" -> f.floorAt(sqrt(SERIES-1));default -> max(0,f.lo()-.1);};
                    w.printf("%.1f,%s,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f\n",t/10.,label,i,1-i,max(0,i-1),pow(2,i-2),2-i,guess(i));
                }
            }
        }
    }
    static void audit()throws IOException{
        try(var w=csv("audit","theta_over_pi,observable,observable_sd,mi2_fig4,mi2_fig3,delta_mi2,implied_correlation,mi4_minus_mi3,chi4_minus_chi3,discord4_minus_discord3")){
            for(int t=0;t<=10;t++){
                Point b=points[1][t],c=points[2][t],d=points[3][t];
                Local q=local[t];
                double diff=b.mi()-q.mi;
                double r=(q.si*q.si-b.sc*b.sc-b.sd*b.sd)/(2*b.sc*b.sd);
                check(abs(diff)<5e-6&&abs(r)<=1);
                w.printf("%.1f,%.7f,%.7f,%.7f,%.7f,%.7f,%.8f,%.7f,%.7f,%.7f\n",
                    t/10.,q.o,q.so,q.mi,b.mi(),diff,r,d.mi()-c.mi(),d.chi-c.chi,d.discord-c.discord);
            }
        }
    }
    static void threshold()throws IOException{
        // An index for a chosen absolute threshold. Distinct disjoint records are NOT inferred.
        try(var w=csv("threshold","theta_over_pi,chi_floor_bits,first_m_meeting_floor,packing_if_equivalent,chi_1,chi_4,mi_4")){
            for(int t=0;t<=10;t++)for(int pct:new int[]{75,80,85,90,92,94,95,99}){
                double cut=pct/100.;
                int k=0;
                for(int m=1;m<=4;m++)if(points[m-1][t].chi>=cut){k=m;break;}
                w.printf("%.1f,%.2f,%d,%d,%.7f,%.7f,%.7f\n",t/10.,cut,k,k==0?0:4/k,
                     points[0][t].chi,points[3][t].chi,points[3][t].mi());
            }
        }
    }
    public static void main(String[] args)throws IOException{
        Locale.setDefault(Locale.ROOT);
        Files.createDirectories(Path.of("results"));
        read();profile();bounds();audit();threshold();
    }
}
