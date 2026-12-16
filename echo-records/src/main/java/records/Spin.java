package records;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;
import static java.nio.charset.StandardCharsets.UTF_8;

/**
 * Inference from means of fragment Holevo information, arXiv:1809.10456v3.
 * A mask i from 1 to 15 is a subset of the four nuclear spins. Bit i-1 in
 * a family is 1 iff that fragment has Holevo information at least q.
 */
public final class Spin {
    static final int[] COUNT={1,4,6,4,1};
    static final double Q=1-exp(-1);
    static final double[] LEVELS={.5,Q,.75,.8,.9,.95,.99,.999};
    static final double[] RADII={0,.001,.01,.025,.05};
    static final List<Family> FAMILIES=enumerate();
    record Family(int[] passing,int packing){}
    record Bounds(int minSingles,int maxSingles,int minPack,int maxPack,int candidates){}
    static boolean hit(int f,int i){return (f & (1<<(i-1)))!=0;}
    static int size(int i){ return Integer.bitCount(i); }
    static List<Family> enumerate(){
        List<Family> result=new ArrayList<>();
        outer:for(int f=0;f<32768;f++){
            int[] passing=new int[5],dp=new int[16];
            for(int i=1;i<=15;i++)if(hit(f,i)){
                passing[size(i)]++;
                for(int j=1;j<=8;j*=2)if(!hit(f,i|j))continue outer;
            }
            // Maximum number of pairwise disjoint passing subsets inside each mask.
            for(int a=1;a<=15;a++)for(int b=a;b>0;b=(b-1)&a)
                if(hit(f,b))dp[a]=max(dp[a],1+dp[a^b]);
            result.add(new Family(passing,dp[15]));
        }
        if(result.size()!=167)throw new AssertionError(result.size());
        return result;
    }
    static Bounds bound(double[] chi,double q,double tol){
        int minS=5,maxS=-1,minP=5,maxP=-1,n=0;
        double cap=min(1,chi[4]+tol);
        // Necessary conditions only. We include equality in the upper limit
        // for failing fragments to obtain conservative closed bounds.
        outer:for(Family f:FAMILIES){
            for(int k=1;k<=4;k++){
                int m=f.passing[k],total=COUNT[k];
                double lo=q*m/total,hi=(cap*m+min(q,cap)*(total-m))/total;
                if(lo>chi[k]+tol+1e-12||hi<chi[k]-tol-1e-12)continue outer;
            }
            n++;
            minS=min(minS,f.passing[1]);maxS=max(maxS,f.passing[1]);
            minP=min(minP,f.packing);maxP=max(maxP,f.packing);
        }
        if(n==0)throw new AssertionError("mean data inconsistent with threshold constraints");
        return new Bounds(minS,maxS,minP,maxP,n);
    }
    static double entropy(double p){
        return p<=0||p>=1?0:-(p*log(p)+(1-p)*log(1-p))/log(2);
    }
    // Fano plus Holevo upper bound: 1-h2(Pe) <= chi, balanced binary input.
    static double errorFloor(double chi){
        double lo=0,hi=.5;
        for(int k=0;k<55;k++){
            double p=(lo+hi)/2;
            if(entropy(p)<1-chi)lo=p; else hi=p;
        }
        return lo;
    }
    static int first(double[] c,double q){
        for(int k=1;k<=4;k++)if(c[k]>=q)return k;
        return 0;
    }
    static PrintWriter out(String file,String header)throws IOException{
        var w=new PrintWriter("results/spin_"+file+".csv",UTF_8);
        w.println(header);
        return w;
    }
    static List<String> data(String name)throws IOException{
        var s=Files.readAllLines(Path.of("data/spin_"+name+".csv"));return s.subList(1,s.size());
    }
    static double d(String s){return Double.parseDouble(s);}
    public static void main(String[] args)throws IOException{
        Locale.setDefault(Locale.ROOT);
        Files.createDirectories(Path.of("results"));
        var groups=new LinkedHashMap<String,SortedMap<Double,double[]>>();
        for(String s:data("fragments")){
            String[] v=s.split(",",-1);
            if(v[0].equals("3b")&&v[1].equals("normalized"))continue; // duplicate display
            double[] a=groups.computeIfAbsent(v[1],z->new TreeMap<>()).computeIfAbsent(d(v[2]),z->new double[5]);
            int k=Integer.parseInt(v[3]);
            if(a[k]!=0)throw new IOException("duplicate");
            a[k]=v[5].isEmpty()?d(v[4]):(d(v[4])+d(v[5]))*.5;
        }
        var ramsey=new TreeMap<Double,Double>();
        for(String s:data("ramsey")){String[] v=s.split(",");ramsey.put(d(v[0]),d(v[2]));}
        if(groups.get("normalized").size()!=22||groups.get("tomography").size()!=2||ramsey.size()!=46)
            throw new IOException("incomplete data");
        double[] hf=new double[4];
        for(String s:data("couplings")){String[] v=s.split(",");hf[Integer.parseInt(v[0])-1]=d(v[1]);}
        try(var summary=out("timeline","correction,time_us,chi1,chi2,chi3,chi4,min_size_at_1_minus_inv_e,R_mean,singles_lo,singles_hi,packing_lo,packing_hi,error_floor_full,ramsey_Sx,abs_X,h2_Sx,chi4_minus_h2_Sx");
            var limits=out("bounds","correction,time_us,threshold_bit,radius_bit,min_size_point,R_mean_point,singles_lo,singles_hi,packing_lo,packing_hi,retained_families");
            var prediction=out("model","time_us,mask,size,overlap,chi_bit,helstrom_error");
            var comparison=out("comparison","time_us,size,mean_chi_normalized,mean_chi_ideal,difference,model_passing,model_error_below_0p1")){
            for(var group:groups.entrySet())for(var row:group.getValue().entrySet()){
                double[] a=row.getValue();double t=row.getKey();
                for(int k=1;k<=4;k++)if(a[k]<=a[k-1]||a[k]>1)throw new IOException("invalid fragment curve");
                String prefix=group.getKey()+","+String.format(Locale.ROOT,"%.4f",t);
                for(double q:LEVELS)for(double r:RADII){
                    int m=first(a,q);
                    double R=m==0?0:4.0/m;
                    Bounds b=bound(a,q,r);
                    limits.printf("%s,%.9f,%.3f,%d,%.7f,%d,%d,%d,%d,%d\n",prefix,q,r,m,R,
                        b.minSingles,b.maxSingles,b.minPack,b.maxPack,b.candidates);
                    if(q==Q&&r==0){
                        summary.printf("%s,%.7f,%.7f,%.7f,%.7f,%d,%.7f,%d,%d,%d,%d,%.8f,",prefix,
                            a[1],a[2],a[3],a[4],m,R,b.minSingles,b.maxSingles,b.minPack,b.maxPack,errorFloor(a[4]));
                        if(ramsey.containsKey(t)){
                            double x=ramsey.get(t);
                            summary.printf("%.7f,%.7f,%.7f,%.7f\n",x,abs(2*x-1),entropy(x),a[4]-entropy(x));
                        }else summary.println(",,,");
                    }
                }
                if(!group.getKey().equals("normalized"))continue;
                double[] sum=new double[5];int[] passing=new int[5],readable=new int[5];
                for(int mask=1;mask<16;mask++){
                    int k=size(mask);
                    double c=1;
                    for(int j=0;j<4;j++)if((mask&(1<<j))!=0)c*=abs(cos(PI*hf[j]*t/1000));
                    double chi=entropy((1+c)/2),pe=(1-sqrt(max(0,1-c*c)))/2;
                    sum[k]+=chi;if(chi>=Q)passing[k]++;if(pe<=.1)readable[k]++;
                    prediction.printf("%.4f,%d,%d,%.9f,%.9f,%.9f\n",t,mask,k,c,chi,pe);
                }
                for(int k=1;k<=4;k++)comparison.printf("%.4f,%d,%.7f,%.9f,%.9f,%d,%d\n",t,k,a[k],
                    sum[k]/COUNT[k],a[k]-sum[k]/COUNT[k],passing[k],readable[k]);
            }
            if(summary.checkError()||limits.checkError()||prediction.checkError()||comparison.checkError())throw new IOException("write failure");
        }
    }
}
