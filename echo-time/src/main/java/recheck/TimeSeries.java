package recheck;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.*;
import static java.lang.Math.*;

/** Ordered measurements, blockwise contrasts, held-out spectral projections. */
public class TimeSeries {
    static final Path DATA=Path.of("data"), OUT=Path.of("results");
    static final int B=4096;
    static final int[] LAGS={1,2,3,4,8,16,32,64,128,256,512,1024};
    static final List<Test> tests=new ArrayList<>();
    static final List<Peak> peaks=new ArrayList<>();
    static PrintWriter moments,counts;
    static void check(boolean ok,String why){if(!ok)throw new IllegalArgumentException(why);}
    static PrintWriter csv(String s,String head)throws Exception{
        var out=new PrintWriter(Files.newBufferedWriter(OUT.resolve(s+".csv")));out.println(head);return out;
    }
    static double two(double z){
        double x=abs(z),phi=exp(-x*x*.5)/sqrt(2*PI);
        if(x>2){double a=0;for(int i=150;i>0;i--)a=i/(a+x);return 2*phi/(a+x);}
        double t=x,v=x;for(int i=1;i<60;i++){t*=x*x/(2*i+1);v+=t;}return 1-2*v*phi;
    }
    static final class Stat {
        double sum,sq;int n;
        void add(double v){sum+=v;sq+=v*v;n++;}
        double se(){return sqrt((sq-sum*sum/n)*n/(n-1.));}
        double z(){return sum/se();}
    }
    record Test(String series,String cause,String response,int lag,long pairs, double raw,
                double adjusted,double se,double z,double half1,double half2){}
    record Peak(String series,String name,int m,int f,double train,double test,double z){}
    static final class Signal {
        String label; byte[] group; double[] v; double mean,sd;
        // Subtract the local probability conditional on both current settings for ETH outputs.
        Signal(String series,String label,byte[] bits,byte[] group){
            this.label=label;this.group=group;int n=bits.length;
            v=new double[n];long total=0,early=0;double sumsq=0;
            for(int i=0;i<n;i+=B){
                int[] count=new int[4],ones=new int[4];
                for(int j=i;j<i+B;j++){int g=group==null?0:group[j];count[g]++;ones[g]+=bits[j];
                    total+=bits[j];if(j<n/2)early+=bits[j];}
                for(int j=i;j<i+B;j++){int g=group==null?0:group[j];
                    v[j]=bits[j]-ones[g]/(double)count[g];sumsq+=v[j]*v[j];}
            }
            mean=total/(double)n;sd=sqrt(sumsq/n);
            moments.printf("%s,%s,%d,%d,%.10f,%.10f,%.10f,%.10f%n",series,label,n,total,mean,
                           early*2./n,(total-early)*2./n,sd);
            scan(series,this);
        }
    }
    // At distinct positions, under permutation of whole rows within a stratum,
    // E[res_i res'_j] = -sum(res res')/(m(m-1)). At lag zero between
    // setting generators, the reference is an independent permutation of one margin.
    static void pair(String series,Signal x,Signal y,byte[] l,byte[] r,boolean concurrent){
        int n=l.length;int[] lag=concurrent?new int[]{0}:LAGS;
        Stat[] st=new Stat[lag.length];for(int j=0;j<lag.length;j++)st[j]=new Stat();
        double[] raw=new double[lag.length],early=new double[lag.length];
        byte[] g=x.group;boolean correct=!concurrent && x.group==y.group;
        for(int i=0;i<n;i+=B){
            double[] v=new double[4];int[] count=new int[4];
            if(correct){
                for(int j=i;j<i+B;j++){int a=g==null?0:g[j];count[a]++;v[a]+=x.v[j]*y.v[j];}
                for(int a=0;a<4;a++)if(count[a]>1)v[a]/=count[a]*(count[a]-1.);
            }
            for(int t=0;t<lag.length;t++){
                int k=lag[t];double xy=0,z=0,fix=0;
                for(int j=i;j<i+B-k;j++){
                    xy+=x.v[j]*y.v[j+k];z+=(l[j]-x.mean)*(r[j+k]-y.mean);
                    if(correct&&g!=null&&g[j]==g[j+k])fix+=v[g[j]];
                }
                if(correct&&g==null)fix=v[0]*(B-k);
                st[t].add(xy+fix);raw[t]+=z;if(i<n/2)early[t]+=xy+fix;
            }
        }
        for(int t=0;t<lag.length;t++){
            int k=lag[t];long m=(long)(B-k)*(n/B);
            double den=m*x.sd*y.sd;
            double baseline=m*sqrt(x.mean*(1-x.mean)*y.mean*(1-y.mean));
            tests.add(new Test(series,x.label,y.label,k,m,raw[t]/baseline,st[t].sum/den,st[t].se()/den,st[t].z(),
                  2*early[t]/den,2*(st[t].sum-early[t])/den));
        }
    }
    static void fft(double[] re,double[] im){
        int n=re.length;
        for(int i=1,j=0;i<n;i++){
            int b=n>>1;while((j&b)!=0){j^=b;b>>=1;}j^=b;
            if(i<j){double v=re[i];re[i]=re[j];re[j]=v;}
        }
        for(int size=2;size<=n;size<<=1){
            int half=size/2;double step=2*PI/size,cr=cos(step),ci=sin(step);
            for(int i=0;i<n;i+=size){
                double u=1,v=0;
                for(int k=0;k<half;k++){
                    int a=i+k,b=a+half;double s=u*re[b]-v*im[b],d=u*im[b]+v*re[b];
                    re[b]=re[a]-s;im[b]=im[a]-d;re[a]+=s;im[a]+=d;
                    double w=u*cr-v*ci;v=v*cr+u*ci;u=w;
                }
            }
        }
    }
    static void scan(String series,Signal s){
        int n=s.v.length/2;
        double[] a=Arrays.copyOf(s.v,n),b=new double[n];fft(a,b);
        int f=0;double best=-1;
        for(int k=n/1024;k<=n/2;k++){
            double t=hypot(a[k],b[k]);if(t>best){best=t;f=k;}
        }
        double theta=2*PI*f/n,phase=atan2(b[f],a[f]);
        Stat score=new Stat();
        for(int i=0;i<n;i+=B){
            double total=0;
            for(int j=i;j<i+B;j++)total+=s.v[n+j]*cos(theta*j-phase);
            score.add(total);
        }
        double scale=(f==n/2?1.:2.)/n;
        peaks.add(new Peak(series,s.label,n,f,best*scale,score.sum*scale,score.z()));
    }
    static void process(String name,byte[][] data,String[] labels,byte[] group){
        Signal[] signals=new Signal[data.length];
        for(int i=0;i<signals.length;i++){
            var s=signals[i]=new Signal(name,labels[i],data[i],i>=2?group:null);
            pair(name,s,s,data[i],data[i],false);
        }
        if(data.length>=2){
            pair(name,signals[0],signals[1],data[0],data[1],true);
            pair(name,signals[0],signals[1],data[0],data[1],false);
            pair(name,signals[1],signals[0],data[1],data[0],false);
        }
        if(data.length==5){
            for(int[] ab:new int[][]{{2,3},{3,2},{0,2},{1,3},{0,3},{1,2},{2,0},{3,1}}){
                int i=ab[0],j=ab[1];pair(name,signals[i],signals[j],data[i],data[j],false);
            }
        }
    }
    static void eth()throws Exception{
        byte[] buf=Files.readAllBytes(DATA.resolve("eth.bin"));
        int n=buf.length*2;check(n==1048576,"ETH length");
        byte[][] v=new byte[5][n];byte[] group=new byte[n];int[][] bins=new int[4][4];
        for(int i=0;i<n;i++){
            int value=15&(buf[i/2]>>(i%2==0?4:0));
            for(int j=0;j<4;j++)v[j][i]=(byte)((value>>(3-j))&1);
            group[i]=(byte)(value>>2);bins[group[i]][value&3]++;
            v[4][i]=(byte)(1^v[2][i]^v[3][i]^(group[i]==1?1:0));
        }
        double chsh=0;
        for(int j=0;j<4;j++){
            int[] c=bins[j];double e=(c[0]-c[1]-c[2]+c[3])/(double)Arrays.stream(c).sum();chsh+=j==1?-e:e;
            counts.printf("%d,%d,%d,%d,%d,%d,%.10f%n",j/2,j%2,c[0],c[1],c[2],c[3],e);
        }
        check(abs(chsh-2.07472446908)<1e-9,"CHSH mismatch");
        System.out.printf("ETH S = %.10f%n",chsh);
        process("ETH",v,new String[]{"A","B","X","Y","win"},group);
    }
    static void settings()throws Exception{
        for(int start:ExtractTime.START){
            byte[] buf=Files.readAllBytes(DATA.resolve("nist-"+start+".bin"));
            int n=buf.length*4;check(n==ExtractTime.N,"RNG length");byte[][] v=new byte[2][n];
            for(int i=0;i<n;i++){int w=3&(buf[i/4]>>(6-2*(i%4)));v[0][i]=(byte)(w>>1);v[1][i]=(byte)(w&1);}
            process("NIST_"+start,v,new String[]{"A","B"},null);
        }
    }
    static void vcsel()throws Exception{
        try(var proof=csv("bch","end,complete_blocks,bits_verified,mismatches,raw_skip,post_skip")){
            for(String end:List.of("head","tail")){
                int n=ExtractTime.N;byte[][] bits=new byte[2][n];
                for(int k=0;k<2;k++){
                    String name="VCSEL_"+(k==0?"raw":"post")+"_"+end;
                    byte[] buf=Files.readAllBytes(DATA.resolve(name+".bin"));check(buf.length==n/8,"QRNG length");
                    for(int i=0;i<n;i++)bits[k][i]=(byte)((buf[i/8]>>(7-i%8))&1);
                    process(name,new byte[][]{bits[k]},new String[]{"bit"},null);
                }
                boolean head=end.equals("head");
                int blocks=(n-(head?0:323))/1023,off=head?0:n-323-blocks*1023,out=head?0:n-blocks*1003;
                int errors=0;int[] taps={0,5,7,8,9,11,13,14,17,18,20};
                for(int b=0;b<blocks;b++)for(int j=0;j<1003;j++){
                    int val=0;for(int t:taps)val^=bits[0][off+b*1023+j+t];
                    errors+=val^bits[1][out+b*1003+j];
                }
                check(errors==0,"BCH check");proof.printf("%s,%d,%d,%d,%d,%d%n",end,blocks,blocks*1003,errors,off,out);
            }
        }
    }
    static void clicks()throws Exception{
        try(var in=new DataInputStream(new BufferedInputStream(new GZIPInputStream(Files.newInputStream(DATA.resolve("nist-clicks.bin.gz")))));
            var report=csv("clicks","from,to,lag,blocks,pairs,observed,expected,excess_per_million,ratio,z,p_approx,p_bonf48_approx,excess_first,excess_second");
            var audit=csv("click_audit","blocks,size,trials,left,right,both,same_pulse,mean_both_if_independent")){
            int[] idx=new int[B],flags=new int[B];
            int L=LAGS.length;
            long[] obs=new long[4*L];double[] exp=new double[4*L],early=new double[4*L];
            Stat[] stats=new Stat[4*L];for(int i=0;i<stats.length;i++)stats[i]=new Stat();
            int blocks=0,prev=-1,left=0,right=0,both=0,pulse=0;double coinc=0;
            while(true){
                int block;
                try{block=in.readInt();}catch(EOFException done){break;}
                check(block>prev,"block order");prev=block;blocks++;
                int length=0;int[] sites=new int[2];int common=0;
                for(int word;(word=in.readUnsignedShort())!=65535;){
                    int j=word>>3;check(j<B&&flags[j]==0,"bad click");
                    idx[length++]=j;flags[j]=(word>>1)&3;
                    sites[0]+=(word>>2)&1;sites[1]+=(word>>1)&1;
                    if(flags[j]==3)common++;pulse+=word&1;
                }
                left+=sites[0];right+=sites[1];both+=common;coinc+=sites[0]*sites[1]/(double)B;
                int[] values=new int[4*L];
                for(int j=0;j<length;j++)for(int i=0;i<L;i++){
                    int pos=idx[j],k=pos+LAGS[i];if(k>=B)break;
                    if(flags[k]==0)continue;
                    for(int dir=0;dir<4;dir++)if((flags[pos]&(2>>(dir/2)))!=0&&(flags[k]&(2>>(dir%2)))!=0)values[dir*L+i]++;
                }
                for(int dir=0;dir<4;dir++)for(int i=0;i<L;i++){
                    int a=dir/2,b=dir%2,k=dir*L+i;
                    double mu=(B-LAGS[i])*(double)(sites[a]*sites[b]-(a==b?sites[a]:common))/(B*(B-1.));
                    obs[k]+=values[k];exp[k]+=mu;stats[k].add(values[k]-mu);
                    if(block<ExtractTime.SIZE/(2*B))early[k]+=values[k]-mu;
                }
                for(int i=0;i<length;i++)flags[idx[i]]=0;
            }
            check(blocks==26116&&left==151633&&right==161467&&both==38276&&pulse==38104,"click validation");
            audit.printf("%d,%d,%d,%d,%d,%d,%d,%.4f%n",blocks,B,blocks*B,left,right,both,pulse,coinc);
            for(int dir=0;dir<4;dir++)for(int i=0;i<L;i++){
                int k=dir*L+i;long pairs=(long)blocks*(B-LAGS[i]);double z=stats[k].z(),p=two(z);
                report.printf("%s,%s,%d,%d,%d,%d,%.7f,%.7f,%.8f,%.7f,%.10g,%.10g,%.5f,%.5f%n",
                        dir<2?"X":"Y",dir%2==0?"X":"Y",LAGS[i],blocks,pairs,obs[k],exp[k],1e6*(obs[k]-exp[k])/pairs,
                        obs[k]/exp[k],z,p,min(1,48*p),early[k],stats[k].sum-early[k]);
            }
        }
    }
    static void save()throws Exception{
        try(var out=csv("lags","series,from,to,lag,pairs,raw_r,local_r,se,z,p_approx,p_bonf,first_half,second_half");
            var spec=csv("spectrum","series,signal,n_training,frequency_bin,period_in_trials,training_amplitude,holdout_projection,z_holdout,p_one_sided,p_bonf")){
            for(Test t:tests){
                double p=two(t.z);
                out.printf("%s,%s,%s,%d,%d,%.10g,%.10g,%.10g,%.8g,%.10g,%.10g,%.10g,%.10g%n",
                      t.series,t.cause,t.response,t.lag,t.pairs,t.raw,t.adjusted,t.se,t.z,p,
                      min(1,p*tests.size()),t.half1,t.half2);
            }
            for(Peak a:peaks){
                double p=two(a.z)/2;if(a.z<0)p=1-p;
                spec.printf("%s,%s,%d,%d,%.10g,%.10g,%.10g,%.8f,%.10g,%.10g%n",
                        a.series,a.name,a.m,a.f,(double)a.m/a.f,a.train,a.test,a.z,p,min(1,p*peaks.size()));
            }
        }
        System.out.printf("%d lag / contemporary tests; %d held-out spectral trials%n",tests.size(),peaks.size());
    }
    public static void main(String[] args)throws Exception{
        Locale.setDefault(Locale.ROOT);Files.createDirectories(OUT);
        check(abs(two(1.96)-.049995790296)<1e-10&&abs(two(4)-6.3342483666e-5)<1e-11,"normal");
        double[] re={0,1,0,-1,0,1,0,-1},im=new double[8];fft(re,im);check(abs(im[2]-4)<1e-10,"FFT");
        try(var a=csv("moments","series,signal,trials,ones,rate,first_half,second_half,local_rms");
            var b=csv("eth_counts","a,b,minusminus,minusplus,plusminus,plusplus,correlation")){
            moments=a;counts=b;eth();settings();vcsel();clicks();save();
        }
    }
}
