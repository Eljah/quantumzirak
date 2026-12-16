package sync;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.*;
import java.util.zip.GZIPOutputStream;
import static java.lang.Long.*;

/** Optional streaming pass over packed detector windows produced by checks/near_import.py. */
public final class Extract {
    static final int M=48, K=M*M;
    static final int[] LAGS={1,2,4,8,16};
    static void within(int[] a,long x){
        while(x!=0){
            int row=numberOfTrailingZeros(x)*M;
            x&=x-1;
            for(long y=x;y!=0;y&=y-1)a[row+numberOfTrailingZeros(y)]++;
        }
    }
    static void between(int[] a,long x,long y){
        for(;x!=0;x&=x-1){
            int row=numberOfTrailingZeros(x)*M;
            for(long m=y;m!=0;m&=m-1)a[row+numberOfTrailingZeros(m)]++;
        }
    }
    static class Count {
        final int[] same=new int[K], shifted=new int[K], crossSame=new int[K], crossShifted=new int[K];
        int[][] list={same,shifted,crossSame,crossShifted};
        int n;
        void add(long a,long b,long c,long d){
            n++;
            within(same,a);within(same,b);within(same,c);within(same,d);
            between(shifted,a,b);between(shifted,c,d);
            between(crossSame,a,c);between(crossSame,b,d);
            between(crossShifted,a,d);between(crossShifted,b,c);
        }
        void sum(Count x){
            n+=x.n;
            for(int j=0;j<4;j++)for(int i=0;i<K;i++)list[j][i]+=x.list[j][i];
        }
        String pair(int i,int j) {
            int a=M*i+j,b=M*j+i;
            return ","+same[a]+","+(shifted[a]+shifted[b])+","+(crossSame[a]+crossSame[b])+","+(crossShifted[a]+crossShifted[b]);
        }
        String stats(int[] dst,int band) {
            long[] v=new long[4];
            for(int i=0;i<K;i++)if(dst[i]==band)for(int k=0;k<4;k++)v[k]+=list[k][i];
            return ","+n+","+v[0]+","+v[1]+","+v[2]+","+v[3];
        }
    }
    record Row(String pairs,String blocks,String lags,String sizes){}
    static Row process(Path root,String basis,int r,int[] dst)throws IOException{
        StringBuilder pair=new StringBuilder(),block=new StringBuilder(),lag=new StringBuilder(),size=new StringBuilder();
        String head=basis+","+r+",";
        int t=r-1;
        byte[] raw=Files.readAllBytes(root.resolve(basis+r+".bits"));
        if(raw.length!=50000*t*6)throw new IOException("File size mismatch");
        Count[] all=new Count[5];for(int i=0;i<5;i++)all[i]=new Count();
        Count peak=new Count();
        long[] h=new long[49],s=new long[2*t];
        int p=0;
        for(int g=0;g<100;g++){
            Count local=new Count();
            for(int p0=0;p0<250;p0++){
                for(int j=0;j<2*t;j++){
                    long bits=0;
                    for(int b=0;b<48;b+=8)bits|=(raw[p++]&255L)<<b;
                    h[bitCount(bits)]++;
                    s[j]=bits;
                }
                for(int k=0;k<5;k++){
                    int l=LAGS[k];
                    Count dest=k==0?local:all[k];
                    for(int z=0;z<t-l;z++){
                        long a=s[z],b=s[z+l],c=s[z+t],d=s[z+t+l];
                        dest.add(a,b,c,d);
                        if(k==0&&(bitCount(a)>=8||bitCount(b)>=8||bitCount(c)>=8||bitCount(d)>=8))
                            peak.add(a,b,c,d);
                    }
                }
            }
            all[0].sum(local);
            block.append(head).append(g).append(local.stats(dst,4)).append('\n');
        }
        for(int i=0;i<h.length;i++)size.append(head).append(i).append(',').append(h[i]).append('\n');
        for(int i=0;i<M;i++)for(int j=i+1;j<M;j++)
            pair.append(head).append(i).append(',').append(j).append(all[0].pair(i,j)).append('\n');
        for(int k=0;k<5;k++)for(int b=0;b<5;b++){
            if(all[k].n!=25000*(t-LAGS[k]))throw new IOException("incomplete");
            lag.append(head).append(LAGS[k]).append(',').append(b).append(all[k].stats(dst,b)).append('\n');
        }
        lag.append(head).append("1,5").append(peak.stats(dst,4)).append('\n');
        System.out.println("Complete "+basis+r);
        return new Row(pair.toString(),block.toString(),lag.toString(),size.toString());
    }
    static PrintWriter csv(String path,String header)throws IOException{
        var f=Files.newOutputStream(Path.of("data/near_"+path));
        var out=new PrintWriter(path.endsWith(".gz")?new GZIPOutputStream(f):f,false,java.nio.charset.StandardCharsets.UTF_8);
        out.print("basis,rounds,"+header+"\n");
        return out;
    }
    public static void main(String[] args)throws Exception{
        int[] dst=new int[K],x=new int[M],y=new int[M];
        for(String line:Files.readAllLines(Path.of("data/near_positions.csv")).subList(1,49)){
            String[] a=line.split(",");int j=Integer.parseInt(a[0]);
            x[j]=Integer.parseInt(a[1]);y[j]=Integer.parseInt(a[2]);
        }
        for(int i=0;i<M;i++)for(int j=0;j<M;j++){
            int u=x[i]-x[j],v=y[i]-y[j],q=u*u+v*v;
            dst[M*i+j]=i==j?-1:q==2?0:q<16?1:q<36?2:q<64?3:4;
        }
        String c=",same,shifted,crossSame,crossShifted";
        var pool=Executors.newFixedThreadPool(3);
        try(var pairs=csv("pairs.csv.gz","i,j"+c);var blocks=csv("blocks.csv","block,windows"+c);
            var lags=csv("lags.csv","lag,band,windows"+c);var sizes=csv("sizes.csv","active,count")){
            List<Future<Row>> futures=new ArrayList<>();
            for(String b:List.of("X","Z"))for(int r:new int[]{250,230,210,190,170,150,130,110,90,70,50,30})
                futures.add(pool.submit(()->process(Path.of(args[0]),b,r,dst)));
            for(var f:futures){
                Row a=f.get();
                pairs.print(a.pairs);blocks.print(a.blocks);lags.print(a.lags);sizes.print(a.sizes);
            }
            for(var out:List.of(pairs,blocks,lags,sizes))if(out.checkError())throw new IOException("Output failure");
        }finally{pool.shutdownNow();}
    }
}
