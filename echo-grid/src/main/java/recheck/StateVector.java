package recheck;
import java.util.*;
import java.util.concurrent.*;
import java.nio.file.*;
import java.util.zip.*;
import java.util.regex.*;
import java.io.*;
import static java.lang.Math.*;

/** Simulate the 16- and 24-qubit circuits, reducing full vectors to counts and moments of rounding cells.
 * Two square blocks of bits are transposed once per rotation layer for cache locality.
 * Only final probabilities matter, so terminal rz and a global phase are omitted.
 */
public final class StateVector{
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
   double norm=0,m2=0;
   for(int j=0;j<D;j++){
     double p=r[j]*r[j]+i[j]*i[j];norm+=p;m2+=p*D*p;r2[j]=D*p;
   }
   check(abs(norm-1)<1e-8);
   Arrays.sort(r2);
   double[] prefix=i2;
   double sum=0,carry=0;
   for(int j=0;j<D;j++){
     prefix[j]=sum;
     double x=r2[j]-carry,t=sum+x;carry=(t-sum)-x;sum=t;
   }
   var rows=new StringBuilder();
   for(int k=-1;k<=4;k++){
     double h=scalb(1.,-k);
     for(int method=0;method<2;method++){
       double cut=method==0?balanced(h):h/2;
       long units=0;int words=0;
       for(int j=0;j==0||cut+(j-1)*h<=r2[D-1];j++){
         double left=j==0?0:cut+(j-1)*h, right=cut+j*h;
         int a=lower(left),b=lower((left+right)*.5),c=lower(right);
         if(c==a)continue;
         double sx=(c==D?sum:prefix[c])-prefix[a];
         int count=c-a;units+=(long)j*count;words+=count;
         rows.append(n+","+num+","+k+","+(method==0?"balanced":"nearest")+","+cut+","+j+","+count+","+(b-a)+","+sx+","+m2+","+rel+","+norm+"\n");
       }
       check(words==D&&(method!=0||units*h==D));
     }
   }
   return rows.toString();
 }
 // Number of ideal words with X strictly smaller than x.
 int lower(double x){
   int l=0,u=D;
   while(l<u){int m=(l+u)>>>1;if(r2[m]<x)l=m+1;else u=m;}
   return l;
 }
 // Sum of integer allocations by the tail-sum identity.
 long allocation(double h,double cut){
   long total=0;
   for(int j=0;cut+j*h<=r2[D-1];j++)total+=D-lower(cut+j*h);
   return total;
 }
 // Hamilton's largest remainder. Pick the midpoint of the gap between
 // the last unpromoted remainder and first promoted remainder.
 double balanced(double h){
   long target=(long)(D/h);
   double l=0,u=h;
   for(int k=0;k<60;k++){
     double m=(l+u)*.5;
     long total=allocation(h,m);
     if(total==target){
       double a=0,b=h;
       for(int j=0;j*h<=r2[D-1];j++){
         double base=j*h;int ix=lower(base+m);
         if(ix>0)a=max(a,r2[ix-1]-base);
         if(ix<D)b=min(b,r2[ix]-base);
       }
       double cut=(a+b)*.5;
       check(a<b&&allocation(h,cut)==target);return cut;
     }
     if(total>target)l=m;else u=m;
   }
   throw new IllegalStateException("Ambiguous boundary or tied remainders");
 }
 public static void main(String[] a)throws Exception{
   if(a.length<1)throw new IllegalArgumentException("StateVector H2.zip [threads] [cache-directory]");
   int threads=a.length>1?Integer.parseInt(a[1]):2;
   Path work=Path.of(a.length>2?a[2]:"target/grid-cache");Files.createDirectories(work);
   for(String s:Files.readAllLines(Path.of("data/observed.csv"))){
     if(s.startsWith("series,"))continue;String[] f=s.split(",");
     if(Integer.parseInt(f[1])<=24)observations.computeIfAbsent(f[1]+"-"+f[3],k->new ArrayList<>()).add(f);
   }
   try(var zip=new ZipFile(a[0])){
     check(ExtractXeb.REV.equals(zip.getComment()));
     List<Path> order=new ArrayList<>();
     for(int n:new int[]{16,24}){
       String root=zip.entries().nextElement().getName().split("/")[0]+"/circuits/N_scan_depth12/N"+n+"_d12_XEB/N"+n+"_d12_r";
       var pool=Executors.newFixedThreadPool(threads);List<Future<?>> futures=new ArrayList<>();
       ThreadLocal<StateVector> sim=ThreadLocal.withInitial(()->new StateVector(n));
       for(int j=1;j<=50;j++){
         int id=j;String name=root+id+"_XEB.qasm";Path dst=work.resolve(n+"-"+j+".csv");order.add(dst);
         if(Files.isRegularFile(dst))continue;
         futures.add(pool.submit(()->{
            String body=sim.get().calculate(id,ExtractXeb.read(zip,name));
            var temp=work.resolve(n+"-"+id+".tmp");Files.writeString(temp,body);Files.move(temp,dst,StandardCopyOption.REPLACE_EXISTING);
            System.out.println(n+" / "+id);return 0;
         }));
       }
       try{for(var v:futures)v.get();}finally{pool.shutdownNow();}
     }
     try(var out=new BufferedWriter(new OutputStreamWriter(new GZIPOutputStream(
       Files.newOutputStream(Path.of("data/cells.csv.gz"))),java.nio.charset.StandardCharsets.UTF_8))){
       out.write("n,id,k,rule,cut,level,words,lower_half,sum_x,m2,max_relative_error,norm\n");
       for(Path p:order)out.write(Files.readString(p));
     }
   }
 }
}
