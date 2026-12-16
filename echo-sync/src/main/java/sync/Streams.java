package sync;

import java.io.*;
import java.nio.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.*;
import static sync.Study.*;
import static java.lang.Math.*;

/** Lags are trial indices. At lag l compare A[t] with B[t+l] on the intersection. */
public final class Streams {
    static final int B=4096, WORDS=B/64;
    static final int[] LAGS={-1024,-512,-256,-128,-64,-32,-16,-8,-4,-2,-1,0,1,2,4,8,16,32,64,128,256,512,1024};
    static final String NIST_SHA="94af31f6f8cadda9ed21fdf1adb7d6154a05a33bba551c11619e5df70b800f06";
    static final Path CACHE=Path.of("data/paired.csv.gz");
    static long slice(long[] x,int at){
        int j=at>>>6,s=at&63;
        return s==0?x[j]:(x[j]>>>s)|(x[j+1]<<(64-s));
    }
    static final class Counts {
        long n,a,b,eq,expectedNumerator;
        void add(long[] x,long[] y,int lag,int width){
            int i=max(0,-lag),j=max(0,lag),m=width-abs(lag);
            int left=0,right=0,diff=0;
            for(int t=0;t<m;t+=64){
                long mask= -1L >>> max(0,64-m+t);
                long v=slice(x,i+t)&mask,w=slice(y,j+t)&mask;
                left+=Long.bitCount(v);right+=Long.bitCount(w);diff+=Long.bitCount(v^w);
            }
            n+=m;a+=left;b+=right;eq+=m-diff;
            expectedNumerator+=(long)left*right+(long)(m-left)*(m-right);
        }
    }
    static final class Block {
        // Bit k is stored at offset k mod 64, low bit first. Extra word is zero padding.
        long[] a=new long[WORDS+1],b=new long[WORDS+1],fa=new long[WORDS+1],fb=new long[WORDS+1],copy=new long[WORDS+1];
        void readEth(byte[] src,int offset){
            for(int j=0;j<WORDS;j++){
                long x=0,y=0;
                for(int i=0;i<16;i++){
                    int v=src[offset+16*j+i]&255;
                    for(int s=6;s>=0;s-=2){
                        int k=i*4+(6-s)/2;
                        x|=((v>>>(s+1))&1L)<<k;
                        y|=((v>>>s)&1L)<<k;
                    }
                }
                a[j]=x;b[j]=y;
            }
        }
        boolean readNist(ByteBuffer file,int pos){
            for(int j=0;j<WORDS;j++){
                long x=0,y=0;
                for(int i=0;i<64;i++){
                    int l=file.get(364733344+pos+64*j+i)-1,r=file.get(8880+pos+64*j+i)-1;
                    if((l|r)>>>1!=0)return false;
                    x|=(long)l<<i; y|=(long)r<<i;
                }
                a[j]=x;b[j]=y;
            }
            return true;
        }
        void accumulate(Counts[][] c,Random r,boolean diagnostic){
            for(int j=0;j<WORDS;j++){
                fa[j]=a[j]^slice(a,64*j+1);
                fb[j]=b[j]^slice(b,64*j+1);
            }
            for(int l=0;l<LAGS.length;l++){
                if(diagnostic&&LAGS[l]!=0)continue;
                c[0][l].add(a,b,LAGS[l],B);
                c[1][l].add(fa,fb,LAGS[l],B-1);
            }
            if(!diagnostic){
                System.arraycopy(b,0,copy,0,WORDS);
                for(int k=0;k<B;k+=1024){
                    int i=k+r.nextInt(1024),j=i/64; long m=1L<<(i%64);
                    copy[j]=(copy[j]&~m)|(a[j]&m);
                }
                c[2][11].add(a,copy,0,B);
            }
        }
    }
    static Counts[][] init(){
        Counts[][] c=new Counts[3][LAGS.length];
        for(Counts[] row:c)Arrays.setAll(row,k->new Counts());
        return c;
    }
    static void save(PrintWriter out,Counts[][] c,String name,int run,int group){
        for(int k=0;k<3;k++)for(int j=0;j<LAGS.length;j++){
            Counts t=c[k][j]; if(t.n==0)continue;
            int m=B-abs(LAGS[j])-(k==1?1:0);
            require(t.n%m==0,"fractional block");
            out.println(name+","+run+","+group+","+new String[]{"bit","flip","injected"}[k]+","+LAGS[j]+","+m+","+t.n+","+t.a+","+t.b+","+t.eq+","+t.expectedNumerator);
        }
    }
    static void prepare(Path clean,Path legacy,Path nist)throws Exception{
        verify(nist,NIST_SHA);
        var z=new GZIPOutputStream(Files.newOutputStream(CACHE));
        try(var out=new PrintWriter(new BufferedWriter(new OutputStreamWriter(z,java.nio.charset.StandardCharsets.US_ASCII)));
            var audit=writer("data/edges.csv")){
            out.println("source,run,group,metric,lag,width,n,a1,b1,equal,expected_numerator");
            audit.println("run,header_equal,real_first512_equal,real_last512_equal");
            var block=new Block(); Random rng=new Random(71638);
            for(int i=1;i<=20;i++){
                String file=String.format("%02d.bin",i);
                byte[] a=Files.readAllBytes(clean.resolve(file)),b=Files.readAllBytes(legacy.resolve(file));
                require(a.length==1<<24 && b.length==a.length,"ETH length");
                require(Arrays.equals(a,0,a.length-128,b,128,b.length),"ETH reference shift");
                int[] edges=new int[3];
                for(int j=0;j<512;j++){
                    int s=6-2*(j%4);
                    for(int q=0;q<3;q++){
                        int v=((q==0?b:a)[(q==2?a.length-128:0)+j/4]>>>s)&3;
                        if(v==0||v==3)edges[q]++;
                    }
                }
                require(edges[0]==0,"unexpected header");
                audit.printf("%d,%d,%d,%d\n",i,edges[0],edges[1],edges[2]);
                for(int mode=0;mode<2;mode++)for(int group=0;group<32;group++){
                    Counts[][] c=init();
                    for(int j=0;j<512;j++){
                        block.readEth(mode==0?a:b,(group*512+j)*(B/4));
                        block.accumulate(c,rng,mode==1);
                    }
                    save(out,c,mode==0?"ETH":"header",i,group);
                }
            }
            try(var in=new RandomAccessFile(nist.toFile(),"r")){
                var data=in.getChannel().map(java.nio.channels.FileChannel.MapMode.READ_ONLY,0,in.length()).order(ByteOrder.LITTLE_ENDIAN);
                var bad=new BitSet();
                for(int[] site:new int[][]{{4144,10},{3888,8}})for(int k=0;k<site[1];k+=2){
                    int a=(int)data.getLong(site[0]+8*k),b=(int)data.getLong(site[0]+8*k+8);
                    require(a>0&&a<=b&&b<107109596,"sync");
                    bad.set(a/B-1,b/B+2);
                }
                int count=0,invalid=0; rng=new Random(71639);
                for(int group=0;group*256<107109596/B;group++){
                    Counts[][] c=init();
                    for(int j=group*256;j<min((group+1)*256,107109596/B);j++){
                        if(bad.get(j))continue;
                        if(!block.readNist(data,j*B)){invalid++;System.out.println("Nonbinary NIST settings in block "+j);continue;}
                        block.accumulate(c,rng,false);count++;
                    }
                    save(out,c,"NIST",1,group);
                }
                require(invalid==2&&count==26114,"NIST count");
            }
            require(!out.checkError(),"write failed");
        }
    }
}
