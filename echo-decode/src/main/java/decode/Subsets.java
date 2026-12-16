package decode;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;
import static java.nio.charset.StandardCharsets.UTF_8;

/** Information available in each subset of five published measurement bits, after the common cut. */
public final class Subsets {
    static String name(int mask){
        String[] bits={"q1","q2","q3","q4","q6"};StringJoiner n=new StringJoiner("+");
        for(int j=4;j>=0;j--)if((mask&(1<<j))!=0)n.add(bits[j]);
        return mask==0?"none":n.toString();
    }
    static double h(int a,int b){
        if(a==0||b==0)return 0;
        double p=a/(double)(a+b);
        return -(p*log(p)+(1-p)*log1p(-p))/log(2);
    }
    public static void main(String[] args)throws Exception{
        Locale.setDefault(Locale.ROOT);Files.createDirectories(Path.of("results"));
        int[][] hist=new int[2][32];int[] n=new int[2],left=new int[2],right=new int[2];int xor=0;
        for(String s:Files.readAllLines(Path.of("data/coherent_ibm.csv"))){
            String[] r=s.split(",");if(!r[0].equals("Nairobi"))continue;
            int b=Integer.parseInt(r[2]),w=Integer.parseInt(r[3],2),m=Integer.parseInt(r[4]);
            if(((w>>3)&1)!=(w&1)||hist[b][w]!=0)throw new IllegalStateException("postselection");
            hist[b][w]=m;n[b]+=m;
            int x=w>>4,y=(w>>2)&1;
            left[b]+=x*m;right[b]+=y*m;if((x^y)==b)xor+=m;
        }
        int N=n[0]+n[1];double[] info=new double[32];int[] opt=new int[32];
        try(var out=new PrintWriter("results/subsets.csv",UTF_8)){
            out.println("mask,bits,size,patterns,correct,best_pct,balanced_pct,mutual_bits");
            for(int mask=0;mask<32;mask++){
                int[][] t=new int[32][2];
                for(int b=0;b<2;b++)for(int w=0;w<32;w++)t[w&mask][b]+=hist[b][w];
                double cond=0,balanced=0;int words=0;
                for(int[] v:t)if(v[0]+v[1]>0){
                    words++;opt[mask]+=max(v[0],v[1]);
                    balanced+=0.5*max(v[0]/(double)n[0],v[1]/(double)n[1]);
                    cond+=(v[0]+v[1])*h(v[0],v[1])/N;
                }
                info[mask]=h(n[0],n[1])-cond;
                out.printf("%d,%s,%d,%d,%d,%.9f,%.9f,%.12f%n",mask,name(mask),Integer.bitCount(mask),
                        words,opt[mask],100.0*opt[mask]/N,100*balanced,info[mask]);
            }
        }
        int best=0;
        for(int k=1;k<32;k*=2)if(opt[k]>opt[best])best=k;
        double independent=0;
        for(int b=0;b<2;b++){
            double p=left[b]/(double)n[b],q=right[b]/(double)n[b],odd=p*(1-q)+q*(1-p);
            independent+=n[b]*(b==1?odd:1-odd)/N;
        }
        if(xor!=opt[20]||xor!=opt[31])throw new IllegalStateException("XOR not optimal on released counts");
        double gap=(xor-opt[best])/(double)N;
        // Bounds paired differences in [-1,1] vs 4 maps of each of five one-bit observations.
        double lower=gap-sqrt(2*log(20/0.05)/N);
        try(var out=new PrintWriter("results/subset_comparison.csv",UTF_8)){
            out.println("n,best_single,correct_single,correct_xor,gap_pp,fixed_xor_lower95_pp,independent_xor_pct,pair_bits,sum_single_bits,interaction_excess_bits,extra_bits_all");
            out.printf("%d,%s,%d,%d,%.10f,%.10f,%.10f,%.12f,%.12f,%.12f,%.12f%n",
                N,name(best),opt[best],xor,gap*100,lower*100,independent*100,info[20],info[16]+info[4],
                info[20]-info[16]-info[4],info[31]-info[20]);
        }
    }
}
