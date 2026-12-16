package scramble;
import static scramble.Paths.*;
import static scramble.Tests.*;
import static java.lang.Math.*;
import java.util.*;

/** Exploratory check using exact one-bit errors, a disjoint set of runs of the same circuits. */
public final class Single {
    static final int R=19999;
    static final String[] MODELS={"flat","last_Z","last_ZZ","pre_RZZ_Pauli"};
    record Item(int events,double diff,double pair,double[] d,double[] p){}
    static Item item(Circuit c,String masks){
        int n=c.n,h=0;int[] hit=new int[n];
        for(String s:masks.split(" ")){
            long u=Long.parseLong(s,16);
            if(Long.bitCount(u)==1){h++;hit[Long.numberOfTrailingZeros(u)]++;}
        }
        double[] md=new double[4],mp=new double[4],s=new double[4];double diff=0,pair=0;
        double center=2*mean(c.polar);
        for(int i=0;i<n;i++){
            double a=c.polar[i],b=c.polar[c.edge[i]];
            double[] w={1,a,a*(1-b),1-b+a*b};
            diff+=hit[i]*(a-b);pair+=hit[i]*(a+b-center);
            for(int k=0;k<w.length;k++){
                s[k]+=w[k];md[k]+=w[k]*(a-b);mp[k]+=w[k]*(a+b-center);
            }
        }
        for(int k=0;k<4;k++){md[k]*=h/s[k];mp[k]*=h/s[k];}
        return new Item(h,diff,pair,md,mp);
    }
    public static void main(String[] args)throws Exception{
        Locale.setDefault(Locale.ROOT);
        var masks=new HashMap<String,String>();
        for(String row:read("data/masks.csv")){
            int j=row.lastIndexOf(',');masks.put(row.substring(0,j),row.substring(j+1));
        }
        List<Item> all=new ArrayList<>();int n=0,occupied=0;double diff=0,pair=0;
        try(var out=out("single_circuits")){
            out.println("series,n,d,id,singles,sum_hit_minus_partner,sum_pair_minus_baseline");
            for(var c:Paths.load()){
                var x=item(c,masks.get(c.prefix));all.add(x);
                n+=x.events;if(x.events>0)occupied++;
                diff+=x.diff;pair+=x.pair;
                out.printf("%s,%d,%.12g,%.12g%n",c.prefix,x.events,x.diff,x.pair);
            }
        }
        try(var out=out("single")){
            out.println("model,events,circuits_with_hits,diff,expected_diff,se_diff,pair,expected_pair,se_pair");
            int m=all.size();double scale=sqrt(m/(m-1.0))/n;
            for(int k=0;k<MODELS.length;k++){
                double d=0,p=0,sd=0,sp=0;
                for(var x:all){d+=x.d[k];p+=x.p[k];}
                for(var x:all){
                    sd+=pow(x.diff-x.d[k]-x.events*(diff-d)/n,2);
                    sp+=pow(x.pair-x.p[k]-x.events*(pair-p)/n,2);
                }
                out.printf("%s,%d,%d,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g%n",
                    MODELS[k],n,occupied,diff/n,d/n,sqrt(sd)*scale,pair/n,p/n,sqrt(sp)*scale);
            }
        }
        // Jointly exchange endpoints of all last-layer pairs in a circuit.
        int extreme=0;long seed=16122030L;var rng=new SplittableRandom(seed);
        for(int r=0;r<R;r++){
            double z=0;
            for(var x:all)z+=rng.nextBoolean()?x.diff:-x.diff;
            if(abs(z)>=abs(diff)-1e-12)extreme++;
        }
        try(var out=out("single_swap")){
            out.println("observed,draws,extreme,p,seed");
            out.printf("%.12g,%d,%d,%.8f,%d%n",diff/n,R,extreme,(extreme+1.0)/(R+1),seed);
        }
    }
}
