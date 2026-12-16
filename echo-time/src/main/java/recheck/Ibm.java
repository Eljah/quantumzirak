package recheck;

import java.nio.file.*;
import java.util.*;
import java.util.regex.*;
import java.security.*;
import java.util.concurrent.*;
import java.io.*;
import static java.lang.Math.*;

/** Sequential 32-bit IBM SamplerV2 records. No network and no external libraries. */
public final class Ibm {
    static final Path ROOT=Path.of("data/ibm"), OUT=Path.of("results");
    static final int BLOCK=100, B=9999;
    static final int[] LAGS={1,2,3,4,5,6,7,8,12,16,24,32};
    static final double[] LOG=new double[20001];
    static final int NPAIRS=10*496, NBIT=10*32*LAGS.length, NWEIGHT=10*LAGS.length;
    record Job(String id,String name,int[] values){}
    static void require(boolean b,String s){if(!b)throw new IllegalStateException(s);}
    static String val(String s,String key){
        var m=Pattern.compile("\""+key+"\"\\s*:\\s*(?:\"([^\"]*)\"|([0-9]+))").matcher(s);
        require(m.find(),key);return m.group(1)==null?m.group(2):m.group(1);
    }
    static List<Job> read() throws Exception{
        Map<String,Job> jobs=new LinkedHashMap<>();Set<String> sources=new HashSet<>();
        var md=MessageDigest.getInstance("SHA-256");StringBuilder a=new StringBuilder("source,job,backend,shots,decision\n");int dup=0;
        for(String line:Files.readAllLines(ROOT.resolve("SHA256SUMS"))){
            var f=line.split("  ");require(f.length==2&&f[1].matches("ibmquantum_[a-z0-9_]+[.]json")&&sources.add(f[1]),"invalid source");
            var path=ROOT.resolve(f[1]);byte[] bytes=Files.readAllBytes(path);
            require(f[0].equals(HexFormat.of().formatHex(md.digest(bytes))),f[1]);
            var s=Files.readString(path); String id=val(s,"job_id"),name=val(s,"backend");
            require(val(s,"n_qubits").equals("32")&&val(s,"circuit").equals("H^32 + measure_all")&&
                    f[1].equals("ibmquantum_"+name+"_"+val(s,"timestamp")+".json"),"circuit");
            int i=s.indexOf('[',s.indexOf("\"raw_integers\""));int j=s.indexOf(']',i);
            int[] v=Arrays.stream(s.substring(i+1,j).split(",")).map(String::trim).mapToInt(Integer::parseUnsignedInt).toArray();
            require(v.length==Integer.parseInt(val(s,"count"))&&(v.length==1000||v.length==10000),"shots");
            Job old=jobs.get(id);
            if(old!=null){
                require(Arrays.equals(old.values,v)&&old.name.equals(name),"conflicting job");dup++;
            }else{
                for(Job prev:jobs.values())require(!Arrays.equals(prev.values,v),"repeated contents");
                jobs.put(id,new Job(id,name,v));
            }
            a.append(f[1]+","+id+","+name+","+v.length+","+(old==null?"included":"duplicate")+"\n");
        }
        require(dup==1&&jobs.size()==10&&jobs.values().stream().mapToInt(t->t.values.length).sum()==46000,"archive");
        Files.writeString(OUT.resolve("ibm_jobs.csv"),a.toString());return new ArrayList<>(jobs.values());
    }
    static double logC(int n,int k){return LOG[n]-LOG[k]-LOG[n-k];}
    // Product of independent hypergeometric PGFs, with each distribution normalized.
    static class Fisher{
        double[] dist,work;int low,span,observed;
        double ev,xx,yy;
        Fisher(int n){dist=new double[n+1];dist[0]=1;work=new double[n+1];}
        void add(int n,int a,int b,int c){
            observed+=c; ev+=(double)a*b/n;xx+=(double)a*(n-a)/n;yy+=(double)b*(n-b)/n;
            int lo=max(a+b-n,0),s=min(a,b)-lo;low+=lo;
            if(s==0)return;
            double[] pmf=new double[s+1];double total=0;
            for(int k=0;k<=s;k++)total+=pmf[k]=exp(logC(a,k+lo)+logC(n-a,b-k-lo)-logC(n,b));
            Arrays.fill(work,0,span+s+1,0);
            for(int k=0;k<=s;k++){
                double q=pmf[k]/total;
                for(int j=0;j<=span;j++)work[j+k]+=dist[j]*q;
            }
            double[] tmp=work;work=dist;dist=tmp;span+=s;
        }
        double p(){
            double tail=0,sum=0,d=abs(observed-ev);
            for(int j=0;j<=span;j++){sum+=dist[j];if(abs(j+low-ev)+1e-8>=d)tail+=dist[j];}
            require(abs(sum-1)<1e-8,"convolution");return min(1,tail/sum);
        }
    }
    static double corr(double xy,double xx,double yy){return xx>0&&yy>0?xy/sqrt(xx*yy):0;}
    static int bit(int x,int j){return x>>>j&1;}
    static String test(Job job,int u,int v,int lag){
        int[] x=job.values;int n=x.length;
        // Unadjusted descriptive correlation uses all pairs, including overlaps.
        int A=0,C=0,D=0;
        for(int t=lag;t<n;t++){int a=bit(x[t-lag],u),b=bit(x[t],v);A+=a;D+=b;C+=a*b;}
        int m=n-lag;
        double raw=corr(C-(double)A*D/m,(double)A*(m-A)/m,(double)D*(m-D)/m);
        // Exact tests match disjoint pairs at each lag and condition on block totals.
        var f=new Fisher(n);double[] r=new double[2]; int used=0,matchedA=0,matchedB=0;
        for(int half=0;half<2;half++){
            double xx=0,yy=0,xy=0;
            for(int i=half*n/2;i<(half+1)*n/2;i+=BLOCK){
                int a=0,b=0,c=0,avail=0;
                int step=lag==0?1:2*lag,width=lag==0?1:lag;
                for(int j=i;j+step<=i+BLOCK;j+=step)for(int t=j;t<j+width;t++){
                    int l=bit(x[t],u),h=bit(x[t+lag],v);a+=l;b+=h;c+=l*h;avail++;
                }
                used+=avail;matchedA+=a;matchedB+=b;f.add(avail,a,b,c);
                xx+=(double)a*(avail-a)/avail;yy+=(double)b*(avail-b)/avail;xy+=c-(double)a*b/avail;
            }
            r[half]=corr(xy,xx,yy);
        }
        double z=corr(f.observed-f.ev,f.xx,f.yy),p=f.p();
        double rawMatched=corr(f.observed-(double)matchedA*matchedB/used,(double)matchedA*(used-matchedA)/used,
                (double)matchedB*(used-matchedB)/used);
        return String.format(Locale.ROOT,"%s,%d,%d,%d,%d,%.9g,%.9g,%.9g,%.9g,%d,%.10g,%.10g,%.9g\n",job.id,u,v,lag,used,
                raw,z,r[0],r[1],r[0]*r[1]>0?1:0,p,min(1.,p*(lag==0?NPAIRS:NBIT)),rawMatched);
    }
    static String drift(Job job){
        StringBuilder sb=new StringBuilder();
        int n=job.values.length/10;
        for(int u=0;u<32;u++){
            int[] s=new int[10];
            for(int i=0;i<job.values.length;i++)s[i/n]+=bit(job.values[i],u);
            int a=Arrays.stream(s).min().getAsInt(),b=Arrays.stream(s).max().getAsInt();
            var f=new Fisher(2*n);f.add(2*n,n,a+b,a);double p=f.p();
            sb.append(job.id+","+u+","+n);
            for(int t:s)sb.append(","+t);
            sb.append(","+((b-a)/(double)n)+","+p+","+min(1,p*320*45)+"\n");
        }return sb.toString();
    }
    // Permute 32-bit words as a whole within blocks. This preserves all within-shot effects.
    static String weight(Job job){
        long seed=0x718733ce55ab1245L^job.id.hashCode();
        var rng=new SplittableRandom(seed);
        int n=job.values.length;
        int[] w=Arrays.stream(job.values).map(Integer::bitCount).toArray();
        int[] z=new int[n];long ss=0;
        for(int i=0;i<n;i+=BLOCK){
            int sum=0;for(int t=i;t<i+BLOCK;t++)sum+=w[t];
            for(int t=i;t<i+BLOCK;t++){z[t]=BLOCK*w[t]-sum;ss+=(long)z[t]*z[t];}
        }
        long[] ref=new long[LAGS.length];int[] ge=new int[LAGS.length];
        for(int j=0;j<=B;j++){
            if(j>0)for(int i=0;i<n;i+=BLOCK)for(int t=i+BLOCK-1;t>i;t--){
                int v=rng.nextInt(i,t+1),b=z[t];z[t]=z[v];z[v]=b;
            }
            for(int h=0;h<LAGS.length;h++){
                int lag=LAGS[h];long score=0;
                for(int i=0;i<n;i+=BLOCK)for(int t=i;t<i+BLOCK-lag;t++)score+=z[t]*z[t+lag];
                // Subtract the finite-block expectation, then compare absolute scores.
                long centered=score*BLOCK*(BLOCK-1)+(BLOCK-lag)*ss;
                if(j==0)ref[h]=centered;else if(abs(centered)>=abs(ref[h]))ge[h]++;
            }
        }
        StringBuilder sb=new StringBuilder();
        for(int h=0;h<LAGS.length;h++){
            int l=LAGS[h];double p=(ge[h]+1.)/(B+1.);
            double rho=ref[h]/((double)ss*(BLOCK-l)*(BLOCK-1));
            sb.append(job.id+","+l+","+rho+","+B+","+ge[h]+","+p+","+min(1,p*NWEIGHT)+"\n");
        }
        return sb.toString();
    }
    // Diagnostic: all pairs within a chosen block, with identical indices
    // before and after local centering. Correlation of within-block residuals
    // has a finite-permutation mean -1/(block-1) at nonzero lags.
    static void sensitivity(List<Job> jobs)throws IOException{
        StringBuilder sb=new StringBuilder("job,bit,lag,block,eligible,r_raw_same_pairs,r_residual_finite_corrected\n");
        for(var job:jobs)for(int u=0;u<32;u++)for(int b:new int[]{50,100,200,500}){
            int n=job.values.length;
            int[] v=new int[n],z=new int[n];long ss=0;
            for(int j=0;j<n;j+=b){
                int a=0;
                for(int t=j;t<j+b;t++){v[t]=bit(job.values[t],u);a+=v[t];}
                for(int t=j;t<j+b;t++){z[t]=b*v[t]-a;ss+=(long)z[t]*z[t];}
            }
            for(int lag:LAGS){
                int total=0,h=0,g=0,overlap=0;long xy=0;
                for(int i=0;i<n;i+=b)for(int t=i;t<i+b-lag;t++){
                    xy+=(long)z[t]*z[t+lag];h+=v[t];g+=v[t+lag];overlap+=v[t]*v[t+lag];total++;
                }
                double raw=corr(overlap-(double)h*g/total,(double)h*(total-h)/total,(double)g*(total-g)/total);
                String centered=ss>0?Double.toString(xy*(double)b/((b-lag)*ss)+1./(b-1)):"";
                sb.append(job.id+","+u+","+lag+","+b+","+total+","+raw+","+centered+"\n");
            }
        }
        Files.writeString(OUT.resolve("ibm_sensitivity.csv"),sb.toString());
    }
    public static void main(String[] args)throws Exception{
        Files.createDirectories(OUT);for(int i=1;i<LOG.length;i++)LOG[i]=LOG[i-1]+log(i);
        Fisher check=new Fisher(4);check.add(4,2,2,2);require(abs(check.p()-1./3)<1e-12,"hypergeometric");
        List<Job> jobs=read();sensitivity(jobs);StringBuilder drift=new StringBuilder("job,bit,decile_shots,ones1,ones2,ones3,ones4,ones5,ones6,ones7,ones8,ones9,ones10,range,p_unselected_pair,p_x14400\n");
        for(Job job:jobs)drift.append(drift(job));Files.writeString(OUT.resolve("ibm_drift.csv"),drift.toString());
        ExecutorService pool=Executors.newFixedThreadPool(min(6,Runtime.getRuntime().availableProcessors()));
        try{
            String header="job,u,v,lag,pairs,r_raw,r_local,r_first,r_second,same_sign,p,p_bonferroni,r_matched_raw\n";
            for(int method=0;method<3;method++){
                StringBuilder out=new StringBuilder(method==0?"job,lag,r_centered,permutations,extreme,p,p_x120\n":header);
                List<Future<String>> lines=new ArrayList<>();
                for(Job job:jobs){
                    if(method==0)lines.add(pool.submit(()->weight(job)));
                    if(method==1)for(int bit=0;bit<32;bit++)for(int lag:LAGS){int u=bit;lines.add(pool.submit(()->test(job,u,u,lag)));}
                    if(method==2)for(int i=0;i<32;i++)for(int j=0;j<i;j++){int u=j,v=i;lines.add(pool.submit(()->test(job,u,v,0)));}
                }
                for(var line:lines)out.append(line.get());
                String name=new String[]{"weight","memory","pairs"}[method];Files.writeString(OUT.resolve("ibm_"+name+".csv"),out.toString());
                System.out.println("IBM "+name+" done");
            }
        }finally{pool.shutdown();}
    }
}
