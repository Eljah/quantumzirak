package recheck;
import java.util.*;
import java.util.concurrent.*;
import java.nio.file.*;
import java.util.zip.*;
import java.util.regex.*;
import java.io.*;
import static java.lang.Math.*;

/** Simulate the 16- and 24-qubit circuits, reducing full vectors to exact CDFs.
 * Two square blocks of bits are transposed once per rotation layer for cache locality.
 * Only final probabilities matter, so terminal rz and a global phase are omitted.
 */
public final class StateVector{
 public static final double[] T={.001,.003,.01,.03,.0625,.10,.125,.25,.30,.50,.75,1,1.5,2};
 public static final double[] EPS={1e-8,3e-8,1e-7,3e-7,5e-7,7e-7,9e-7,1e-6,3e-6,1e-5,3e-5,1e-4,3e-4,1e-3,3e-3};
 static final Pattern U=Pattern.compile("U1q\\(([^,*]+)\\*pi,([^*]+)\\*pi\\) q\\[(\\d+)\\];");
 final int n,b,m,D;
 double[] r,i,r2,i2;
 static void check(boolean x){if(!x)throw new IllegalArgumentException("Check H2 inputs and rotations");}
 StateVector(int n){this.n=n;b=n/2;m=1<<b;D=1<<n;r=new double[D];i=new double[D];r2=new double[D];i2=new double[D];}
 private void rotations(double[][] gates,boolean flipped){
   double[] R=r,I=i;int w=m;
   for(int start=0;start<D;start+=w){
     for(int j=0;j<b;j++){
       var v=gates[flipped?b-1-j:n-1-j];
       double c=v[0],s=v[1],t=v[2];int q=1<<j;
       for(int x=start;x<start+w;x+=2*q)for(int a=x;a<x+q;a++){
         int h=a+q;double u=R[a],v0=I[a],z=R[h],y=I[h];
         R[a]=c*u-s*z+t*y;I[a]=c*v0-s*y-t*z;
         R[h]=c*z+s*u+t*v0;I[h]=c*y+s*v0-t*u;
       }
     }
   }
 }
 private void transpose(){
   int w=m;
   for(int a=0;a<w;a+=32)for(int c=0;c<w;c+=32)
     for(int x=a;x<a+32;x++)for(int y=c;y<c+32;y++){
       r2[y*w+x]=r[x*w+y];i2[y*w+x]=i[x*w+y];
     }
   double[] t=r;r=r2;r2=t;t=i;i=i2;i2=t;
 }
 private void zz(int[] edges,boolean flip){
   int[] h=new int[m],l=new int[m];
   for(int j=0;j<b;j++){
     int x=n-1-edges[j*2],y=n-1-edges[2*j+1];
     if(flip){x=(x+b)%n;y=(y+b)%n;}
     for(int p=0;p<m;p++){
       if(x<b)l[p]^=((p>>x)&1)<<j;else h[p]^=((p>>(x-b))&1)<<j;
       if(y<b)l[p]^=((p>>y)&1)<<j;else h[p]^=((p>>(y-b))&1)<<j;
     }
   }
   // Rzz(pi/2) multiplies unequal bits by i relative to equal bits.
   double[] c={1,0,-1,0},s={0,1,0,-1},R=r,I=i;
   for(int a=0;a<m;a++){
     int ah=h[a];
     for(int j=0;j<m;j++){
       int k=Integer.bitCount(ah^l[j])&3,idx=(a<<b)+j;
       double u=R[idx],v=I[idx];R[idx]=c[k]*u-s[k]*v;I[idx]=s[k]*u+c[k]*v;
     }
   }
 }
 static double[] thresholds(int n){
   var t=new TreeSet<Double>();for(double w:T){t.add(w);t.add(w*.5);}
   for(double e:EPS){double s=scalb(e*e,n);if(s<=2){t.add(s);t.add(s*.5);}}
   return t.stream().mapToDouble(z->z).toArray();
 }
 static Map<String,List<String[]>> observations=new HashMap<>();
 String calculate(int num,String qasm){
   Arrays.fill(r,0);Arrays.fill(i,0);r[0]=1;
   double[][] gate=new double[n][];int[] pairs=new int[n];int cnt=0,u=0,z=0,layer=0;boolean flip=false;
   for(String line:qasm.split("\\R")){
     if(line.startsWith("U1q")){
       Matcher x=U.matcher(line);check(x.matches()&&cnt==0&&layer<=12);
       int j=Integer.parseInt(x.group(3));check(u++==j);
       double th=PI*Double.parseDouble(x.group(1))/2,p=PI*Double.parseDouble(x.group(2));
       gate[j]=new double[]{cos(th),sin(th)*sin(p),sin(th)*cos(p)};
       if(u==n){rotations(gate,flip);transpose();flip=!flip;rotations(gate,flip);}
     }else if(line.startsWith("RZZ")){
       var y=ExtractXeb.ZZ.matcher(line);check(y.matches()&&u==n);
       pairs[cnt++]=Integer.parseInt(y.group(1));pairs[cnt++]=Integer.parseInt(y.group(2));
       if(cnt==n){zz(pairs,flip);layer++;cnt=0;u=0;}
     }else if(line.startsWith("rz(")){check(layer==12&&u==n);z++;}
     else check(line.isBlank()||line.matches("(OPENQASM|include|qreg|creg|measure).*"));
   }
   check(cnt==0&&u==n&&layer==12&&z==n);
   double err=0,rel=0;
   var obs=observations.get(n+"-"+num);check(obs.size()==20);
   for(var f:obs){
     int j=Integer.parseInt(f[4],2);if(flip)j=(j>>b)|((j&(m-1))<<b);
     double p=Double.parseDouble(f[8]),e=abs(r[j]*r[j]+i[j]*i[j]-p);
     err=max(err,e);rel=max(rel,e/p);
   }
   if(rel>1e-7)throw new IllegalArgumentException(n+" "+num+" err "+err+" rel "+rel);
   double[] t=thresholds(n);int[] cnts=new int[t.length+1];double[] sum=new double[t.length+1];
   double norm=0,m2=0;
   for(int j=0;j<D;j++){
     double p=r[j]*r[j]+i[j]*i[j],x=D*p;norm+=p;m2+=x*p;
     int a=0,v=t.length;
     while(a<v){int l=(a+v)>>>1;if(x<t[l])v=l;else a=l+1;}
     cnts[a]++;sum[a]+=p;
   }
   check(abs(norm-1)<1e-8);
   var result=new StringBuilder();int k=0;double prob=0;
   String common=n+","+num+","+norm+","+m2+","+err+","+rel+",";
   for(int j=0;j<t.length;j++){
     k+=cnts[j];prob+=sum[j];result.append(common).append(t[j]).append(",").append(k).append(",").append(k/(double)D).append(",").append(prob).append('\n');
   }
   return result.toString();
 }
 // Alternative readout channel: exactly one randomly selected bit flips
 // after truncation at X=0.5. The final transpose simply permutes bit labels.
 String readout(int id){
   double[] low=new double[n],any=new double[n];
   double cut=.5/D,retained=0;
   for(int j=0;j<D;j++){r2[j]=r[j]*r[j]+i[j]*i[j];if(r2[j]>=cut)retained+=r2[j];}
   for(int j=0;j<D;j++)if(r2[j]<cut){
     boolean lower=r2[j]<.5*cut;
     for(int bit=0;bit<n;bit++){
       double source=r2[j^(1<<bit)];
       if(source>=cut){any[bit]+=source;if(lower)low[bit]+=source;}
     }
   }
   StringBuilder rows=new StringBuilder();
   for(int bit=0;bit<n;bit++){
     int q=n-1-((bit+b)%n); // odd number of transposes (13)
     check(any[bit]>0 && low[bit]<=any[bit]);
     rows.append(n+","+id+","+q+","+retained+","+any[bit]/retained+","+low[bit]/retained+"\n");
   }
   return rows.toString();
 }
 public static void main(String[] a)throws Exception{
   if(a.length<1)throw new IllegalArgumentException("StateVector H2.zip [threads] [cache-directory]");
   int threads=a.length>1?Integer.parseInt(a[1]):2;
   Path work=Path.of(a.length>2?a[2]:"target/state-cache");Files.createDirectories(work);
   for(String s:Files.readAllLines(Path.of("data/observed.csv"))){
     if(s.startsWith("series,"))continue;String[] f=s.split(",");
     if(Integer.parseInt(f[1])<=24)observations.computeIfAbsent(f[1]+"-"+f[3],k->new ArrayList<>()).add(f);
   }
   try(var zip=new ZipFile(a[0])){
     check(ExtractXeb.REV.equals(zip.getComment()));
     List<Path> order=new ArrayList<>(), readouts=new ArrayList<>();
     for(int n:new int[]{16,24}){
       String root=zip.entries().nextElement().getName().split("/")[0]+"/circuits/N_scan_depth12/N"+n+"_d12_XEB/N"+n+"_d12_r";
       var pool=Executors.newFixedThreadPool(threads);List<Future<?>> futures=new ArrayList<>();
       ThreadLocal<StateVector> sim=ThreadLocal.withInitial(()->new StateVector(n));
       for(int j=1;j<=50;j++){
         int id=j;String name=root+id+"_XEB.qasm";Path dst=work.resolve(n+"-"+j+".csv");order.add(dst);
         Path alt=work.resolve(n+"-"+id+"-readout.csv");readouts.add(alt);
         if(Files.isRegularFile(dst)&&Files.isRegularFile(alt))continue;
         futures.add(pool.submit(()->{
            String body=sim.get().calculate(id,ExtractXeb.read(zip,name));
            var temp=work.resolve(n+"-"+id+".tmp");Files.writeString(temp,body);Files.move(temp,dst,StandardCopyOption.REPLACE_EXISTING);
            Files.writeString(temp,sim.get().readout(id));Files.move(temp,alt,StandardCopyOption.REPLACE_EXISTING);
            System.out.println(n+" / "+id);return 0;
         }));
       }
       try{for(var v:futures)v.get();}finally{pool.shutdownNow();}
     }
     try(var out=Files.newBufferedWriter(Path.of("data/ideal_cdf.csv"))){
       out.write("n,id,norm,m2,max_probability_error,max_relative_error,t,words,uniform_mass,ideal_mass\n");
       for(Path p:order)out.write(Files.readString(p));
     }
     try(var out=Files.newBufferedWriter(Path.of("data/readout.csv"))){
       out.write("n,id,qubit,retained,Pr_below_0_5,Pr_below_0_25\n");
       for(Path p:readouts)out.write(Files.readString(p));
     }
   }
 }
}
