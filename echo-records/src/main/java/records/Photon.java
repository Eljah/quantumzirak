package records;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;

/** Photonic Darwinism. Input estimates come from tomography, not independent counts. */
public final class Photon {
    private static final int ALL=31;
    private static final double TOL=.005;
    private record Bar(String key,double mean,double lo,double hi){
        double value(int j){return j==0?mean:(j<0?lo-TOL:hi+TOL);}
    }
    private static List<String[]> data(String name)throws IOException{
        return Files.readAllLines(Path.of("data/photon_"+name+".csv")).stream().skip(1)
                .map(t->t.split(",",-1)).toList();
    }
    private static PrintWriter out(String name,String header)throws IOException{
        var w=new PrintWriter("results/photon_"+name+".csv", StandardCharsets.UTF_8);
        w.println(header); return w;
    }
    private static int mask(String s){
        int m=0;for(char c:s.toCharArray())m|=1<<(c-'2');
        if(m>31||Integer.bitCount(m)!=s.length())throw new IllegalArgumentException(s);
        return m;
    }
    private static double d(String v){return Double.parseDouble(v);}
    private static void check(boolean b){if(!b)throw new IllegalArgumentException("unexpected input");}
    private static double h(double p){
        return p<=0||p>=1?0:-(p*log(p)+(1-p)*log1p(-p))/log(2);
    }
    /** Scan partitions once by requiring the first subset to contain the lowest unused bit. */
    private static int scan(Bar[] bars,int rem,int n,int scenario,double worst,String code,double[] scores,String[] groups){
        if(rem==0){
            if(worst>scores[n]){scores[n]=worst;groups[n]=code;}
            return 1;
        }
        int count=0;
        for(int a=rem;a>0;a=(a-1)&rem)if((a&Integer.lowestOneBit(rem))!=0)
            count+=scan(bars,rem^a,n+1,scenario,min(worst,bars[a].value(scenario)),
                  code+(n==0?"":"+")+bars[a].key,scores,groups);
        return count;
    }
    private static void fragments(String state,Bar[] b,PrintWriter packing,PrintWriter bounds,PrintWriter sub){
        for(int m=1;m<=ALL;m++){
            Bar v=b[m];double low=v.value(-1);
            sub.printf("%s,%s,%d,%.7f,%.7f,%.7f,%.7f%n",state,v.key,v.key.length(),v.mean,
                    b[ALL].mean-v.mean,max(0,v.mean-1),max(0,low-1));
        }
        for(int j:new int[]{0,-1,1}){
            double[] scores=new double[6];String[] groups=new String[6];
            int count=scan(b,ALL,0,j,Double.POSITIVE_INFINITY,"",scores,groups);
            check(count==52);
            String mode=j==0?"central":(j<0?"low":"high");
            for(int k=1;k<=5;k++)
                packing.printf("%s,%s,%d,%.7f,%s,%d%n",state,mode,k,scores[k],groups[k],count);
        }
        for(int j:new int[]{0,-1}){
            double I=b[ALL].value(j);
            bounds.printf("%s,%s,%.7f,%.7f,%.7f,%.7f%n",state,j==0?"central":"low",I,I/2,max(0,I-1),min(1,2-I));
        }
    }
    public static void main(String[] args)throws IOException{
        Locale.setDefault(Locale.ROOT);Files.createDirectories(Path.of("results"));
        Map<String,Bar[]> states=new LinkedHashMap<>();
        for(var v:data("fragments")){
            var b=states.computeIfAbsent(v[0],key->new Bar[32]);int m=mask(v[1]);check(b[m]==null);
            b[m]=new Bar(v[1],d(v[2]),d(v[3]),d(v[4]));
            check(b[m].lo<=b[m].mean&&b[m].hi>=b[m].mean);
        }
        check(states.size()==2);
        try(var p=out("partitions","state,mode,parts,max_min_qmi_bits,example,partitions_scanned");
            var e=out("entropy","state,mode,qmi_all,S_system_lower,global_dephasing_gain_lower,separable_weight_upper");
            var u=out("subsets","state,fragment,size,qmi_bits,lost_vs_full,coherent_info_positive_lower,lower_stress");
            var m=out("paths","state,panel,order,count,fragment,fig3_minus_fig4,fig4_minus_chi_minus_discord,chi,discord");
            var f=out("records","state,strong_records,sd_down,definition,F_used,target_overlap,all_match_lower,two_abs_cross_lower,separable_weight_upper_from_F,z_info_fano_lower,z_info_affinity_lower,z_info_lower")){
            for(var s:states.entrySet())fragments(s.getKey(),s.getValue(),p,e,u);
            int paths=0;
            for(var v:data("paths")){
                double I=states.get(v[0])[mask(v[4])].mean,delta=I-d(v[5]),diff=d(v[5])-d(v[6])-d(v[7]);
                check(abs(delta)<.006&&abs(diff)<.006);paths++;
                m.printf("%s,%s,%s,%s,%s,%.7f,%.7f,%s,%s%n",v[0],v[1],v[2],v[3],v[4],delta,diff,v[6],v[7]);
            }
            check(paths==20);
            for(var v:data("summary")){
                for(int j:new int[]{0,3})for(boolean root:new boolean[]{false,true}){
                    double F=d(v[2])-j*d(v[3]),g=root?F*F:F;
                    double cross=max(0.,2*g-1);
                    // Classical affinity with any product distribution is bounded
                    // by the angle to the perfect uniform copy pair.
                    double affinity=g<=.5?0:-log(.5+sqrt(g*(1-g)))/log(2);
                    double best=affinity;
                    var bars=states.get(v[0]);String info="";
                    if(bars!=null){
                        double hz=bars[ALL].value(j==0?0:-1)/2;
                        double fano=max(0,hz-h(min(.5,1-g)));
                        best=max(best,fano);
                        info=String.format(Locale.ROOT,"%.7f",fano);
                    }
                    f.printf("%s,%s,%d,%s,%.7f,%.7f,%.7f,%.7f,%.7f,%s,%.7f,%.7f%n",v[0],v[1],j,
                      root?"root":"overlap",F,g,g,cross,1-cross,info,affinity,best);
                }
            }
        }
    }
}
