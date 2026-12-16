package recheck;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.*;
import static java.lang.Math.*;
import static recheck.TimeSeries.*;

/** A separate, disjoint slice tests a preselected next-bit predictor.
 * No assumption that two fragments of the same experiment are independent devices.
 */
public class Confirm {
    static final int BLOCKS=8192;
    static final int[] TAPS={0,5,7,8,9,11,13,14,17,18,20};
    static byte[] unpack(byte[] a){
        byte[] v=new byte[a.length*8];
        for(int i=0;i<v.length;i++)v[i]=(byte)((a[i/8]>>(7-i%8))&1);
        return v;
    }
    static byte[] pack(byte[] v){
        byte[] a=new byte[v.length/8];for(int i=0;i<v.length;i++)a[i/8]|=(byte)(v[i]<<(7-i%8));return a;
    }
    public static void extra(Path p,Path out)throws Exception{
        ExtractTime.verify(p,ExtractTime.LASER);
        try(var z=new ZipFile(p.toFile())){
            for(String step:List.of("raw","post")){
                String f="VCSEL_"+step+"_head.txt.gz";
                int n=BLOCKS*(step.equals("raw")?1023:1003);
                byte[] bits=new byte[n];
                var e=z.stream().filter(a->a.getName().endsWith("/data/"+f)).findFirst().orElseThrow();
                try(var in=new BufferedInputStream(new GZIPInputStream(z.getInputStream(e),65536))){
                    int i=0;
                    while(i<n*2){int c=in.read();if(c==10||c==13)continue;
                        check(c==48||c==49,"ASCII");if(i>=n)bits[i-n]=(byte)(c-48);i++;}
                }
                Files.write(out.resolve("check_"+step+".bin"),pack(bits));
            }
        }
    }
    static void repeat(PrintWriter w,String series,byte[] x,int size){
        Stat score=new Stat();
        long same=0,total=0,ones=0;double expected=0;
        for(int i=0;i<x.length;i+=size){
            int k=0,match=0;
            for(int j=i;j<i+size;j++){k+=x[j];if(j!=i&&x[j-1]==x[j])match++;}
            double mu=(k*(double)(k-1)+(size-k)*(double)(size-k-1))/size;
            score.add(match-mu);same+=match;expected+=mu;total+=size-1;ones+=k;
        }
        w.printf("%s,%d,%d,%d,%d,%.7f,%.9f,%.9f,%.9f,%.9f,%.7f,%.9g%n",
            series,size,x.length,ones,total,expected,same/(double)total,expected/total,score.sum/total,
            score.se()/total,score.z(),min(1,2*two(score.z())));
    }
    // Exact permutation reference for equality of two complete outcomes under
    // identical choices. Each stratum has its own arbitrary four-outcome probabilities.
    static void sameBasis()throws Exception{
        byte[] input=Files.readAllBytes(DATA.resolve("eth.bin"));
        int[] data=new int[input.length*2];for(int i=0;i<data.length;i++)data[i]=(input[i/2]>>(4-4*(i%2)))&15;
        try(var out=csv("reuse","lag,eligible,observed,expected,excess_probability,extra_copy_fraction,se_fraction,upper95_simultaneous,z,p_x12")){
            for(int d:LAGS){
                int hits=0,pairs=0;double expected=0;Stat stat=new Stat();
                for(int i=0;i<data.length;i+=B){
                    int[] freq=new int[16];for(int j=i;j<i+B;j++)freq[data[j]]++;
                    double[] q=new double[4];
                    for(int a=0;a<4;a++){
                        int m=0;double t=0;
                        for(int j=0;j<4;j++){int f=freq[4*a+j];m+=f;t+=f*(f-1.);}
                        q[a]=t/(m*(m-1.));
                    }
                    double diff=0;
                    for(int j=i;j<i+B-d;j++){
                        int v=data[j],u=data[j+d];if((v>>2)!=(u>>2))continue;
                        int eq=v==u?1:0;double mu=q[v>>2];
                        pairs++;hits+=eq;expected+=mu;diff+=eq-mu;
                    }
                    stat.add(diff);
                }
                double pct=stat.sum/(pairs-expected),se=stat.se()/(pairs-expected);
                out.printf("%d,%d,%d,%.7f,%.10g,%.10g,%.10g,%.10g,%.8g,%.9g%n",
                    d,pairs,hits,expected,stat.sum/pairs,pct,se,pct+2.639*se,stat.z(),min(1,12*two(stat.z())));
            }
        }
    }
    public static void main(String[] args)throws Exception{
        Locale.setDefault(Locale.ROOT);Files.createDirectories(OUT);
        if(args.length==1)extra(Path.of(args[0]),DATA);
        byte[] raw=unpack(Files.readAllBytes(DATA.resolve("check_raw.bin")));
        byte[] post=unpack(Files.readAllBytes(DATA.resolve("check_post.bin")));
        check(raw.length==BLOCKS*1023&&post.length==BLOCKS*1003,"holdout size");
        for(int b=0;b<BLOCKS;b++)for(int j=0;j<1003;j++){
            int val=0;for(int t:TAPS)val^=raw[b*1023+j+t];
            check(val==post[b*1003+j],"BCH verification");
        }
        try(var w=csv("confirm","series,block_size,bits,ones,adjacent_pairs,expected_repeats,observed_rate,expected_rate,excess,se,z,p_x2")){
            for(int size:new int[]{4,1,16}){
                repeat(w,"raw",raw,size*1023);repeat(w,"post",post,size*1003);
            }
        }
        sameBasis();
    }
}
