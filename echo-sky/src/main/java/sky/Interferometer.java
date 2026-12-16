package sky;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;

/** Sidereal sensitivity check using independently detrended block cross-products. */
public final class Interferometer {
    private static final String[] LINES={"K1","S1","P1","S2","K2","M2","O1","N2"};
    private static final int K=2*LINES.length;
    private record Block(double[][] g, Map<String,double[]> rhs, int n){}
    private record Series(String name, int days){}
    private static BufferedReader read(String file)throws IOException{
        return Files.newBufferedReader(Path.of("data/interf_"+file+".csv"));
    }
    private static PrintWriter writer(String file,String header)throws IOException{
        var w=new PrintWriter(Files.newBufferedWriter(Path.of("results/interf_"+file+".csv")));
        w.println(header);return w;
    }
    private static Map<Series,Map<Integer,Block>> load()throws IOException{
        var data=new LinkedHashMap<Series,Map<Integer,Block>>();
        try(var in=new BufferedReader(new InputStreamReader(
                new GZIPInputStream(Files.newInputStream(Path.of("data/interf_gram.csv.gz"))),StandardCharsets.UTF_8))){
            in.readLine();String s;
            while((s=in.readLine())!=null){
                String[] v=s.split(",");
                Series key=new Series(v[0],Integer.parseInt(v[1]));
                int n=Integer.parseInt(v[3]),i=Integer.parseInt(v[4]);
                var b=data.computeIfAbsent(key,k->new LinkedHashMap<>()).computeIfAbsent(Integer.parseInt(v[2]),
                        h->new Block(new double[K][K],new LinkedHashMap<>(),n));
                if(n!=b.n||b.g[i][i]!=0 || v.length!=i+6)throw new IOException(s);
                for(int j=0;j<=i;j++)b.g[i][j]=b.g[j][i]=Double.parseDouble(v[5+j]);
            }
        }
        try(var in=read("rhs")){
            in.readLine();String s;
            while((s=in.readLine())!=null){
                String[] v=s.split(",");
                Block b=data.get(new Series(v[0],Integer.parseInt(v[1]))).get(Integer.parseInt(v[2]));
                double[] r=new double[K];
                for(int j=0;j<K;j++)r[j]=Double.parseDouble(v[j+4]);
                b.rhs.put(v[3],r);
            }
        }
        return data;
    }
    private static double[] solve(double[][] a,double[] b){
        // Cholesky after projecting out an intercept and slope in each time block.
        int n=b.length;
        double[][] l=new double[n][n];
        for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
            double q=a[i][j];
            for(int k=0;k<j;k++)q-=l[i][k]*l[j][k];
            if(i==j&&q<=1.e-10)throw new IllegalStateException("Nonpositive pivot");
            l[i][j]=i==j?Math.sqrt(q):q/l[j][j];
        }
        double[] x=b.clone();
        for(int i=0;i<n;i++){
            for(int k=0;k<i;k++)x[i]-=l[i][k]*x[k];
            x[i]/=l[i][i];
        }
        for(int i=n-1;i>=0;i--){
            for(int k=i+1;k<n;k++)x[i]-=l[k][i]*x[k];
            x[i]/=l[i][i];
        }
        return x;
    }
    private record Fit(double[] beta,double inflation){}
    private static Fit fit(List<Block> groups,int nlines,int omit,String column){
        int n=2*nlines;
        double[][] g=new double[n][n];
        double[] v=new double[n];
        for(int k=0;k<groups.size();k++)if(k!=omit){
            var b=groups.get(k);double[] r=b.rhs.get(column);
            for(int i=0;i<n;i++) {
                v[i]+=r[i];
                for(int j=0;j<n;j++)g[i][j]+=b.g[i][j];
            }
        }
        // Standard error factor for K1 relative to identical drift treatment and K1 alone.
        double[] h0=new double[n];h0[0]=1;
        double[] h1=new double[n];h1[1]=1;
        double tr=solve(g,h0)[0]+solve(g,h1)[1];
        double tr0=(g[0][0]+g[1][1])/(g[0][0]*g[1][1]-g[0][1]*g[0][1]);
        return new Fit(solve(g,v),Math.sqrt(tr/tr0));
    }
    private static void subtract(List<Block> groups,String observed,String reference,String result){
        for(Block b:groups){
            double[] v=b.rhs.get(observed).clone(),w=b.rhs.get(reference);
            for(int j=0;j<K;j++)v[j]-=w[j];
            b.rhs.put(result,v);
        }
    }
    private static String fmt(double x){return Double.isNaN(x)?"NA":String.format(Locale.ROOT,"%.12g",x);}
    private static void ring()throws IOException{
        var records=load();
        try(var out=writer("fits","archive,days,blocks,n,model,channel,line,cos,sin,amplitude,omit_min,omit_max,jackknife_vector_se");
            var ratios=writer("control","archive,days,model,channel,line,obs,proxy,obs_minus_proxy,relative_residual,phase_difference_rad");
            var drift=writer("sampling","archive,days,model,overlap,delta_rayleigh,standard_error_factor_K1,solar_to_K1_min,solar_to_K1_max");
            var meta=read("meta")){
            meta.readLine();
            Map<String,double[]> geo=new HashMap<>();String row;
            while((row=meta.readLine())!=null){
                String[] c=row.split(",");
                geo.put(c[0],new double[]{Double.parseDouble(c[5]),Double.parseDouble(c[4])*.00273790935});
            }
            for(var e:records.entrySet()){
                String id=e.getKey().name;int days=e.getKey().days;
                var blocks=new ArrayList<>(e.getValue().values());
                String ref=switch(id){case "G06"->"opp";case "LOD"->"c04";case "G22"->"model";default->throw new IOException(id);};
                subtract(blocks,"obs",ref,"res");
                if(id.equals("G22"))subtract(blocks,"obs_hz","model_hz","res_hz");
                int n=blocks.stream().mapToInt(Block::n).sum();
                for(int l:new int[]{1,2,7,8}){
                    String tag=switch(l){case 1->"solo";case 2->"dual";case 7->"joint";default->"extended";};
                    Map<String,double[]> beta=new LinkedHashMap<>();
                    for(String key:blocks.get(0).rhs.keySet()){
                        var f=fit(blocks,l,-1,key);beta.put(key,f.beta);
                        if(key.equals("obs")){
                            double[][] transfer=new double[2][2];
                            // response to a pure solar unit sinusoid with arbitrary initial phase
                            for(int j=0;j<2;j++){
                                double[][] g=new double[2*l][2*l];double[] r=new double[2*l];
                                for(Block b:blocks)for(int i=0;i<2*l;i++){
                                    for(int k=0;k<2*l;k++)g[i][k]+=b.g[i][k];
                                    r[i]+=b.g[i][2+j];
                                }
                                transfer[j]=Arrays.copyOf(solve(g,r),2);
                            }
                            double a=transfer[0][0],b=transfer[0][1],c=transfer[1][0],d=transfer[1][1];
                            double m=Math.hypot(a+d,b-c),p=Math.hypot(a-d,b+c);
                            drift.printf(Locale.ROOT,"%s,%d,%s,%.10f,%.10f,%.10f,%.10f,%.10f%n",id,days,tag,
                                    geo.get(id)[0],geo.get(id)[1],f.inflation,Math.abs(m-p)/2,(m+p)/2);
                        }
                        var leave=new ArrayList<double[]>();
                        if(days!=0)for(int k=0;k<blocks.size();k++)leave.add(fit(blocks,l,k,key).beta);
                        for(int j=0;j<2*l;j+=2){
                            double x=f.beta[j],y=f.beta[j+1];
                            double low=Double.NaN,high=Double.NaN,se=Double.NaN;
                            if(!leave.isEmpty()){
                                double ax=0,ay=0;
                                low=Double.POSITIVE_INFINITY;high=0;
                                for(double[] h:leave){
                                    double amp=Math.hypot(h[j],h[j+1]);
                                    low=Math.min(amp,low);high=Math.max(amp,high);ax+=h[j];ay+=h[j+1];
                                }
                                ax/=leave.size();ay/=leave.size();double s=0;
                                for(double[] h:leave)s+=Math.pow(h[j]-ax,2)+Math.pow(h[j+1]-ay,2);
                                se=Math.sqrt(s*(leave.size()-1.)/leave.size());
                            }
                            out.printf(Locale.ROOT,"%s,%d,%d,%d,%s,%s,%s,%s,%s,%s,%s,%s,%s%n",id,days,blocks.size(),n,tag,key,LINES[j/2],
                                    fmt(x),fmt(y),fmt(Math.hypot(x,y)),fmt(low),fmt(high),fmt(se));
                        }
                    }
                    for(int j=0;j<2*l;j+=2){
                        double[] a=beta.get("obs"),b=beta.get(ref);
                        double x=Math.hypot(a[j],a[j+1]),y=Math.hypot(b[j],b[j+1]);
                        double delta=Math.hypot(a[j]-b[j],a[j+1]-b[j+1]);
                        double phi=Math.atan2(a[j+1]*b[j]-a[j]*b[j+1],a[j]*b[j]+a[j+1]*b[j+1]);
                        ratios.printf(Locale.ROOT,"%s,%d,%s,%s,%s,%s,%s,%s,%s,%s%n",id,days,tag,ref,LINES[j/2],
                                fmt(x),fmt(y),fmt(delta),fmt(delta/x),fmt(phi));
                    }
                }
            }
        }
    }
    private static void ligo()throws IOException{
        try(var in=read("ligo");var out=writer("ligo","line,expected_uHz,published_uHz,offset_nHz,offset_in_resolution,psd_over_same_solar")){
            Map<String,double[]> lines=new LinkedHashMap<>();
            in.readLine();String s;
            while((s=in.readLine())!=null){
                String[] a=s.split(",");lines.put(a[0],new double[]{Double.parseDouble(a[1])/86400,Double.parseDouble(a[2]),Double.parseDouble(a[3])});
            }
            for(var e:lines.entrySet()){
                double[] v=e.getValue();double ratio=v[2]/lines.get("S"+e.getKey().charAt(1))[2];
                out.printf(Locale.ROOT,"%s,%.10f,%.10f,%.9f,%.9f,%.9f%n",e.getKey(),1e6*v[0],1e6*v[1],1e9*(v[1]-v[0]),(v[1]-v[0])/2.4e-8,ratio);
            }
        }
    }
    public static void run()throws IOException{ring();ligo();}
    public static void main(String[] args)throws IOException{run();}
}
