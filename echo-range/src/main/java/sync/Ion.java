package sync;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;

/** Across-row controls on archived ion shots, and within-shot round comparisons. */
public final class Ion {
    static PrintWriter out(String name,String header)throws IOException{
        var w=new PrintWriter(Files.newBufferedWriter(Path.of("results/ion_"+name+".csv")));
        w.println(header);return w;
    }
    static int[] ints(String s){return Arrays.stream(s.split(" ")).mapToInt(Integer::parseInt).toArray();}
    static int choose(int n){return n*(n-1)/2;}
    static int hits(int mask){return choose(Integer.bitCount(mask));}
    static class Match{
        int rows,same,cross;
        int[] discord=new int[6];
        void add(int a,int b){
            rows+=2;same+=hits(a)+hits(b);
            cross+=Integer.bitCount(a)*Integer.bitCount(b)-Integer.bitCount(a&b);
            discord[Integer.bitCount(a^b)]++;
        }
        double exact(){
            // T=(same-cross). Condition on the two-bit totals separately for each ion.
            int span=0;
            for(int n=2;n<=5;n++)span+=discord[n]*choose(n);
            double[] d=new double[2*span+1];d[span]=1;
            int current=0;
            for(int n=2;n<=5;n++)for(int repeat=0;repeat<discord[n];repeat++){
                double[] z=new double[d.length];
                for(int mask=0;mask<(1<<n);mask++){
                    int x=2*Integer.bitCount(mask)-n;
                    int shift=(x*x-n)/2;
                    for(int j=span-current;j<=span+current;j++)z[j+shift]+=d[j]/(1<<n);
                }
                current+=choose(n);d=z;
            }
            double p=0;
            for(int j=same-cross+span;j<d.length;j++)p+=d[j];
            return min(1.,p);
        }
    }
    static void terminal()throws IOException{
        var a=new LinkedHashMap<String,Match>();
        for(String line:Files.readAllLines(Path.of("data/ion_masks.csv")).subList(1,130)){
            var r=line.split(",",-1);
            int[] masks=new int[Integer.parseInt(r[5])];int width=Integer.parseInt(r[6]);
            if(!r[8].isEmpty())for(String p:r[8].split(" ")){
                var v=p.split(":");masks[Integer.parseInt(v[0])]=Integer.parseInt(v[1]);
            }
            int[] chk=new int[width];
            for(int w:masks)for(int j=0;j<width;j++)chk[j]+=(w>>j)&1;
            if(!Arrays.equals(chk,ints(r[7])))throw new IllegalArgumentException();
            boolean read=Integer.parseInt(r[3])>0;
            // Also examine 1..50 instead of selecting a favorable control offset.
            for(int lag=0;lag<=(read?50:1);lag++){
                int step=max(lag,1),start=lag==0?1:0;
                String key=(read?"positive":"zero")+","+step+","+start;
                Match m=a.computeIfAbsent(key,k->new Match());
                for(int i=start;i+2*step<=masks.length;i+=2*step)
                    for(int j=i;j<i+step;j++){
                        m.add(masks[j],masks[j+step]);
                        if(read && lag==1)for(String label:List.of(r[0],r[0]+"_"+r[1]))
                            a.computeIfAbsent(label+",1,0",k->new Match()).add(masks[j],masks[j+step]);
                    }
            }
        }
        try(var w=out("terminal","group,lag,offset,shots,same,cross,discord2,discord3,discord4,discord5,p_exact,p_adj_51")){
            a.forEach((k,v)->{
                double p=v.exact(); int[] d=v.discord;
                w.printf("%s,%d,%d,%d,%d,%d,%d,%d,%.12g,%s%n",k,v.rows,v.same,v.cross,d[2],d[3],d[4],d[5],p,
                        k.startsWith("positive,")?String.format(Locale.ROOT,"%.12g",min(1.,51*p)):"NA");
            });
        }
    }

    record Block(String series,String kind,int rounds,int parity,int n,int step,int id,
                 long trials,long edges,long count,long ends,long diff,int[] levels,int[] grad){
        static Block parse(String line){
            String[] t=line.split(",");
            return new Block(t[0]+"_"+t[1],t[2],Integer.parseInt(t[3]),Integer.parseInt(t[4]),Integer.parseInt(t[5]),
                Integer.parseInt(t[6]),Integer.parseInt(t[7]),Long.parseLong(t[8]),Long.parseLong(t[9]),
                Long.parseLong(t[10]),Long.parseLong(t[11]),Long.parseLong(t[12]),ints(t[13]),ints(t[14]));
        }
    }
    // Sum of pair weights under independently swapping the two sets of 25 trajectories
    // for each column inside each block. Opposite global signs have identical scores.
    static int[] states(int[] weights,int n){
        if(weights.length!=choose(n))throw new IllegalArgumentException();
        int[] z=new int[1<<(n-1)];
        for(int mask=0;mask<z.length;mask++){
            int t=0;
            for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)
                z[mask]+=weights[t++]*((((mask>>i)^(mask>>j))&1)==0?1:-1);
        }
        return z;
    }
    static double logBound(double x,List<int[]> values,long observed){
        double f=-x*observed;
        for(int[] v:values){
            int hi=Integer.MIN_VALUE;
            for(int a:v)hi=max(hi,a);
            double m=0;
            for(int a:v)m+=exp(x*(a-hi));
            f+=x*hi+log(m/v.length);
        }
        return f;
    }
    static double optimize(long obs,List<int[]> values){
        // Every nonnegative x yields a valid bound. Finding its minimum tightens that bound.
        if(obs<=0)return 0;
        double lo=0,hi=1;
        for(int t=0;t<65;t++){
            double d=(hi-lo)/3;
            if(logBound(lo+d,values,obs)<logBound(hi-d,values,obs))hi-=d;else lo+=d;
        }
        return (hi+lo)/2;
    }
    static void coarsen(List<Block> rows,boolean grad,PrintWriter w){
        var r=rows.get(0);
        for(int k:new int[]{1,2,4,10,20}){
            Map<String,int[]> agg=new LinkedHashMap<>();
            for(var b:rows){
                String name=b.rounds+","+b.parity+","+(b.id/k);
                int[] a=agg.computeIfAbsent(name,key->new int[choose(r.n)]);
                int[] v=grad?b.grad:b.levels;
                for(int j=0;j<v.length;j++)a[j]+=v[j];
            }
            long obs=0,var=0;
            List<int[]> values=new ArrayList<>();
            for(var a:agg.values()){
                values.add(states(a,r.n));
                for(long t:a){obs+=t;var+=t*t;}
            }
            double x=optimize(obs,values);
            double p=min(1.,exp(logBound(x,values,obs)));
            w.printf("%s,%d,%s,%d,%d,%d,%d,%.12g,%.12g,%.12g%n",r.series,r.step,grad?"edge":"level",
                50*k,agg.size(),obs,var,x,p,min(1.,48*p));
        }
    }
    static void report(List<Block> rows,boolean grad,PrintWriter w,PrintWriter pair,PrintWriter half){
        var r=rows.get(0);
        List<int[]> values=new ArrayList<>();
        int n=r.n,step=r.step;
        String key=r.series+","+r.kind+","+step+","+(grad?"edge":"level");
        long same=0,cross=0,den=0,obs=0,var=0,raw=0,base=0;
        long[] sums=new long[choose(n)],vs=new long[sums.length];
        long[] sides=new long[2],vsides=new long[2];
        for(Block b:rows){
            int[] a=grad?b.grad:b.levels;
            int[] v=states(a,n);values.add(v);
            obs+=v[0];
            if(grad){
                raw+=b.ends;
                base+=b.ends-b.diff;
                same+=b.diff;
                den+=2*b.edges;
            }else{
                raw+=b.count;
                same+=b.count;
                den+=b.trials;
            }
            sides[b.parity]+=v[0];
            for(int t=0;t<a.length;t++){
                long sq=(long)a[t]*a[t];
                var+=sq;vs[t]+=sq;vsides[b.parity]+=sq;sums[t]+=a[t];
            }
        }
        cross=same-obs;
        double x=optimize(obs,values);
        double up=min(1.,exp(logBound(x,values,obs)));
        w.printf("%s,%d,%d,%d,%d,%d,%d,%d,%d,%.9f,%.9f,%.14g,%.12g,%.12g%n",
                key,rows.size()*50,den,raw,base,same,cross,obs,var,1e6*obs/den,var==0?0:obs/sqrt(var),x,up,min(1.,up*48));
        if(r.kind.equals("flip")){
            int t=0;
            for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
                pair.printf("%s,%d,%d,%d,%d,%d,%.9f%n",key,i,j,den/choose(n),sums[t],vs[t],1e6*sums[t]*choose(n)/den);t++;
            }
            for(int j=0;j<2;j++)half.printf("%s,%d,%d,%d,%.9f%n",key,j,sides[j],vsides[j],sides[j]/sqrt(vsides[j]));
        }
    }
    public static void run()throws IOException{
        Locale.setDefault(Locale.ROOT);
        Files.createDirectories(Path.of("results"));
        terminal();
        Map<String,List<Block>> groups=new LinkedHashMap<>();
        List<String> lines=Files.readAllLines(Path.of("data/ion_blocks.csv"));
        for(String l:lines.subList(1,lines.size())){
            Block b=Block.parse(l);
            groups.computeIfAbsent(b.series+"_"+b.step,k->new ArrayList<>()).add(b);
        }
        if(groups.size()!=24)throw new IllegalArgumentException();
        String h="series,kind,step,measure,";
        try(var w=out("rounds",h+"shots,denominator,joint11,shift11,same,cross,score,null_variance,ppm,z,lambda,p_upper,p_upper_48");
            var g=out("coarse","series,step,measure,rows_per_block,blocks,score,null_variance,lambda,p_upper,p_upper_48");
            var p=out("pairs",h+"group_i,group_j,denominator,score,null_variance,ppm");
            var t=out("parity",h+"target_parity,score,null_variance,z")){
            for(var blocks:groups.values())for(boolean grad:new boolean[]{false,true}){
                report(blocks,grad,w,p,t);
                if(blocks.get(0).kind.equals("flip"))coarsen(blocks,grad,g);
            }
        }
    }
    public static void main(String[] args)throws IOException{run();}
}
