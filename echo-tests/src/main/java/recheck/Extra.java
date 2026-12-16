package recheck;

import java.io.*;
import java.util.*;
import java.nio.file.*;
import static java.lang.Math.*;

public class Extra{
 static final int B=50000, M=50;
 static final List<Block> blocks=new ArrayList<>();
 static PrintWriter out(String name,String header)throws Exception{
   PrintWriter o=new PrintWriter(Files.newBufferedWriter(Path.of("results",name+".csv")));
   o.println(header);return o;
 }
 static void check(boolean b){if(!b)throw new IllegalStateException("data check failed");}
 static double sq(double x){return x*x;}
 static double dot(double[] u,double[] v){double s=0;for(int i=0;i<u.length;i++)s+=u[i]*v[i];return s;}
 static double sum(double[] x){double s=0;for(double y:x)s+=y;return s;}
 static double avg(double[] x){return sum(x)/x.length;}
 static double[] center(double[] x){double[] t=x.clone();double m=avg(x);for(int i=0;i<x.length;i++)t[i]-=m;return t;}
 static double sd(double[] x){double[] v=center(x);return sqrt(dot(v,v)/(v.length-1));}
 static double[] z(double[] x){
   double[] y=center(x);double s=sd(x);check(s>1e-7);
   for(int i=0;i<y.length;i++)y[i]/=s;return y;
 }
 static double[] residual(double[] x,List<double[]> basis){
   double[] u=x.clone();
   for(var v:basis){double b=dot(u,v)/dot(v,v);for(int i=0;i<u.length;i++)u[i]-=b*v[i];}return u;
 }
 static class Circuit{
   int n,d,id;long[] shots;int[] edges;double avgC,v,price,failure,wrong,ind;
   double[] growth;
   long[] pairs;
   Circuit(int n,int d,int id,long[] shots,int[] edges){
     this.n=n;this.d=d;this.id=id;this.shots=shots;this.edges=edges;
   }
   void finish(String[] cost){
     price=Double.parseDouble(cost[8]);long[] light=new long[n];
     for(int i=0;i<n;i++)light[i]=1L<<i;
     double prev=1;growth=new double[d/2];
     for(int j=0;j<d/2;j++){
       int a=0;
       for(int i=j*n;i<(j+1)*n;i+=2){
         int l=edges[i],r=edges[i+1];light[l]=light[r]=light[l]|light[r];a+=2*Long.bitCount(light[l]);
       }
       double m=(double)a/n;growth[j]=m-prev;v=max(v,growth[j]);avgC+=m/(d/2);prev=m;
     }
     double h1=0,h2=0;int nt=shots.length;
     for(long mask:shots){
       int h=Long.bitCount(mask);h1+=h;h2+=h*h;if(h>0)failure+=1./nt;
     }
     wrong=h1/(n*nt);
     ind=(h2-h1)/(nt*n*(n-1))-(h1*h1-h2)/(nt*(nt-1)*n*n);
     pairs=Arrays.stream(shots).filter(h->Long.bitCount(h)==2).toArray();
     check(abs(wrong-Double.parseDouble(cost[7]))<1e-7 && abs(avgC-Double.parseDouble(cost[11]))<1e-6 &&
           abs(failure+Double.parseDouble(cost[6])-1)<1e-6 && nt==Integer.parseInt(cost[4]));
   }
   int pairHits(int offset,long[] masks){
     int k=0,start=(d-1-offset)*n;
     for(long m:masks)for(int j=start;j<start+n;j+=2)if(m==((1L<<edges[j])|(1L<<edges[j+1])))k++;
     return k;
   }
 }
 static class Block{
   Circuit[] cs=new Circuit[M];int n,d;double[] C=new double[M],V=C.clone(),K=C.clone(),F=C.clone(),E=C.clone();
   Block(int n,int d){this.n=n;this.d=d;}
   void arrays(){
     for(int i=0;i<M;i++){
       var c=cs[i];C[i]=c.avgC;V[i]=c.v;K[i]=c.price;F[i]=c.failure;E[i]=c.wrong;
     }
   }
 }
 static String key(int n,int d){return String.format("%03d-%03d",n,d);}
 static void load()throws Exception{
   var masks=Files.readAllLines(Path.of("data/masks.csv"));var edges=Files.readAllLines(Path.of("data/h2_edges.csv"));
   var map=new TreeMap<String,Block>();
   for(int l=1;l<masks.size();l++){
     var a=masks.get(l).split(",");var b=edges.get(l).split(",");
     for(int j=0;j<4;j++)check(a[j].equals(b[j]));
     int n=Integer.parseInt(a[1]),d=Integer.parseInt(a[2]),id=Integer.parseInt(a[3])-1;
     var group=map.computeIfAbsent(key(n,d),k->new Block(n,d));
     int[] link=Arrays.stream(b[4].split(" ")).mapToInt(Integer::parseInt).toArray();
     long[] sh=Arrays.stream(a[4].split(" ")).mapToLong(s->Long.parseLong(s,16)).toArray();
     var c=group.cs[id];
     if(c==null||n==40)runs.add(new Run(n,d,id,sh,link));
     if(c!=null){
       check(d==12 && Arrays.equals(c.edges,link));
       if(n==56){check(Arrays.equals(c.shots,sh));continue;}
       check(n==40);long[] t=Arrays.copyOf(c.shots,c.shots.length+sh.length);
       System.arraycopy(sh,0,t,c.shots.length,sh.length);sh=t;
     }
     group.cs[id]=new Circuit(n,d,id,sh,link);
   }
   for(String line:Files.readAllLines(Path.of("data/cost.csv"))){
     if(line.startsWith("series,"))continue;
     var r=line.split(",");var c=map.get(key(Integer.parseInt(r[1]),Integer.parseInt(r[2]))).cs[Integer.parseInt(r[3])-1];c.finish(r);
   }
   blocks.addAll(map.values());check(blocks.size()==19);
   int shots=0,positive=0,fail=0;double ind=0;
   try(var o=out("circuits","n,d,id,shots,failures,wrong_rate,pair_excess,cone,peak,logcost,deltas")){
     for(Block b:blocks){b.arrays();for(Circuit c:b.cs){
       shots+=c.shots.length;int err=(int)round(c.failure*c.shots.length);fail+=err;ind+=c.ind;
       if(c.ind>0)positive++;
       o.printf("%d,%d,%d,%d,%d,%.9f,%.9f,%.8f,%.8f,%.8f,",c.n,c.d,c.id+1,c.shots.length,err,c.wrong,c.ind,c.avgC,c.v,c.price);
       for(double x:c.growth)o.printf(" %.6f",x);o.println();
     }}
   }
   check(shots==24000);
   System.out.printf("Nshots=%d failed=%d pairIndexMean=%.8f nPositive=%d%n",shots,fail,ind/(blocks.size()*M),positive);
 }
 static void pairs()throws Exception{
   // Randomly reassign entire measured geometries inside a block. Repeated shots stay together.
   int G=blocks.size(),n2=0;double theory=0;int[] total=new int[4];double[] nullAvg=new double[4];
   int[][][][] h=new int[G][M][M][4];int[] layerCount=new int[12];
   try(var o=out("pair_groups","n,d,two_errors,uniform_expected,last,one_before,two_before,three_before,random_graph_expected_last,mean_D")){
     for(int g=0;g<G;g++){
       var b=blocks.get(g);int ng=0;int[] t=new int[4];double exp=0,ind=0;
       for(int i=0;i<M;i++){
         var c=b.cs[i];ng+=c.pairs.length;ind+=c.ind/M;
         for(int j=0;j<M;j++)for(int k=0;k<4;k++){
           int y=h[g][i][j][k]=b.cs[j].pairHits(k,c.pairs);
           if(i==j)t[k]+=y;
           if(k==0)exp+=y/(double)M;nullAvg[k]+=y/(double)M;
         }
         for(int j=0;j<b.d/2;j++)layerCount[j]+=c.pairHits(j,c.pairs);
       }
       for(int j=0;j<4;j++)total[j]+=t[j];
       n2+=ng;theory+=ng/(b.n-1.);
       o.printf("%d,%d,%d,%.5f,%d,%d,%d,%d,%.5f,%.9f%n",b.n,b.d,ng,ng/(b.n-1.),t[0],t[1],t[2],t[3],exp,ind);
     }
   }
   int[][] res=new int[4][B];var random=new SplittableRandom(1144792);
   int[] idx=new int[M];for(int i=0;i<M;i++)idx[i]=i;
   for(int turn=0;turn<B;turn++)for(int g=0;g<G;g++){
     for(int j=M-1;j>0;j--){int k=random.nextInt(j+1),t=idx[j];idx[j]=idx[k];idx[k]=t;}
     for(int j=0;j<M;j++){
       var t=h[g][j][idx[j]];for(int r=0;r<4;r++)res[r][turn]+=t[r];
     }
   }
   try(var o=out("pairs","offset_from_end,two_errors,paired,fraction,uniform_expected,empirical_null_mean,null_q025,null_q975,p_two_sided_bonf4")){
     for(int r=0;r<4;r++){
       int w=0;for(int y:res[r])if(abs(y-nullAvg[r])>=abs(total[r]-nullAvg[r])-1e-9)w++;
       Arrays.sort(res[r]);o.printf("%d,%d,%d,%.8f,%.5f,%.5f,%d,%d,%.8f%n",r,n2,total[r],total[r]/(double)n2,theory,nullAvg[r],res[r][B/40],res[r][B-1-B/40],min(1.,4.*(w+1)/(B+1)));
     }
   }
   System.out.println("Number of paired two-bit errors at each output layer "+Arrays.toString(layerCount));
 }
 static double[] leverage(List<double[]> q){
   double[] h=new double[M];for(var v:q){
     double den=dot(v,v);check(den>1e-9);for(int j=0;j<M;j++)h[j]+=sq(v[j])/den;
   }return h;
 }
 static List<double[]> nuisance(double[]... rows){
   var list=new ArrayList<double[]>();double[] one=new double[M];Arrays.fill(one,1);list.add(one);
   for(double[] r:rows)list.add(residual(r,list));return list;
 }
 static void effects()throws Exception{
   int G=blocks.size();
   double[] a=new double[3],freq=new double[3],tot=new double[3],seF=new double[3],seE=new double[3],seS=new double[3];
   String[] labels={"coverage","peak","logcost"};
   try(var t=out("parts_by_group","n,d,feature,beta_fail_pp,beta_wrong_pp,from_frequency_pp,from_conditional_extent_pp,mean_wrong_when_failed,peak_mean,peak_sd")){
     for(Block b:blocks){
       double[][] z={z(b.C),z(b.V),z(b.K)};
       for(int k=0;k<3;k++){
         var basis=nuisance(z[(k+1)%3],z[(k+2)%3]);
         double[] x=residual(z[k],basis);basis.add(x);
         double[] h=leverage(basis),uf=residual(b.F,basis),ue=residual(b.E,basis);
         double f=dot(x,b.F)/dot(x,x),e=dot(x,b.E)/dot(x,x);
         double mu=sum(b.E)/sum(b.F);
         a[k]+=f;tot[k]+=e;freq[k]+=f*mu;
         for(int i=0;i<M;i++){
           double w=x[i]/dot(x,x)/(1-h[i]);
           seF[k]+=sq(w*uf[i]);seE[k]+=sq(w*ue[i]);
           // linearization of pooled severity mu and HC3 slope terms
           seS[k]+=sq(w*(ue[i]-mu*uf[i])-f*(b.E[i]-mu*b.F[i])/sum(b.F));
         }
         t.printf("%d,%d,%s,%.7f,%.7f,%.7f,%.7f,%.8f,%.7f,%.7f%n",b.n,b.d,labels[k],f*100,e*100,100*f*mu,100*(e-f*mu),mu,avg(b.V),sd(b.V));
       }
     }
   }
   double w=100./G;
   try(var o=out("parts","feature,fail_pp,se_fail,wrong_pp,se_wrong,from_frequency_pp,from_conditional_extent_pp,se_extent")){
     for(int j=0;j<3;j++)o.printf("%s,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f%n",labels[j],a[j]*w,sqrt(seF[j])*w,tot[j]*w,sqrt(seE[j])*w,freq[j]*w,(tot[j]-freq[j])*w,sqrt(seS[j])*w);
   }
 }
 static void peaks()throws Exception{
   // Null excludes peak, allows a separate adjustment for coverage and cost in every size-depth block.
   String[] labels={"peak","positive_part_above_0","positive_part_above_halfSD","positive_part_above_1SD"};
   int T=8,G=blocks.size();double[][] scores=new double[M*G][T];
   double[] slope=new double[T],den=new double[T],Z=new double[T],se=new double[T];int offset=0;
   for(Block b:blocks){
     var basis=nuisance(z(b.C),z(b.K));double[] h=leverage(basis);
     double[] V=z(b.V);
     for(int k=0;k<4;k++){
       double[] pred=V.clone();if(k>0)for(int i=0;i<M;i++)pred[i]=max(0,pred[i]-.5*(k-1));
       double[] x=residual(pred,basis);var full=new ArrayList<>(basis);full.add(x);double[] h1=leverage(full);
       for(int j=0;j<2;j++){
         int test=2*k+j;
         double[] y=j==0?b.F:b.E,u=residual(y,basis),v=residual(y,full);
         double dd=dot(x,x);
         slope[test]+=dot(x,y)/dd;
         for(int i=0;i<M;i++){
           double s=x[i]*u[i]/dd/sqrt(1-h[i]);scores[offset+i][test]=s;den[test]+=s*s;
           se[test]+=sq(x[i]*v[i]/dd/(1-h1[i]));
         }
       }
     }offset+=M;
   }
   for(int j=0;j<T;j++){den[j]=sqrt(den[j]);Z[j]=abs(slope[j])/den[j];}
   var rng=new SplittableRandom(176772);int[] local=new int[T],glob=new int[T];
   for(int it=0;it<B;it++){
     double[] p=new double[T];
     for(double[] row:scores){int s=rng.nextBoolean()?1:-1;for(int j=0;j<T;j++)p[j]+=s*row[j];}
     double maxT=0;for(int j=0;j<T;j++){double z=abs(p[j])/den[j];maxT=max(maxT,z);if(z>=Z[j])local[j]++;}
     for(int j=0;j<T;j++)if(maxT>=Z[j])glob[j]++;
   }
   try(var o=out("peaks","feature,response,slope_pp,low95_pp,high95_pp,p_approx,p_max8")){
     for(int j=0;j<T;j++){
       double w=100./G,e=1.96*sqrt(se[j]);o.printf("%s,%s,%.7f,%.7f,%.7f,%.7f,%.7f%n",labels[j/2],j%2==0?"failure":"wrong_bit",w*slope[j],w*(slope[j]-e),w*(slope[j]+e),(local[j]+1.)/(B+1),(glob[j]+1.)/(B+1));
     }
   }
 }
 // Center on each physical series and each qubit separately, then average repeated geometries.
 record Run(int n,int d,int id,long[] s,int[] edges){}
 static List<Run> runs=new ArrayList<>();
 static void connected()throws Exception{
   // For a pair (i,j), E[X_i X_j] in one shot minus E[X_i X_j] across distinct shots.
   double[][][] cov=new double[blocks.size()*M][4][2];int[] repeats=new int[blocks.size()*M];
   for(Run r:runs){
     int pos=-1;for(int j=0;j<blocks.size();j++)if(blocks.get(j).n==r.n&&blocks.get(j).d==r.d)pos=j*M+r.id;
     check(pos>=0);repeats[pos]++;
     int n=r.n,m=r.s.length;int[] cnt=new int[n];int[][] both=new int[n][n];
     for(long h:r.s)for(int i=0;i<n;i++)if((h&(1L<<i))!=0){cnt[i]++;for(int j=0;j<n;j++)if((h&(1L<<j))!=0)both[i][j]++;}
     double sum=0;double[][] C=new double[n][n];
     for(int i=0;i<n;i++)for(int j=0;j<i;j++){
       double value=(m*both[i][j]-cnt[i]*cnt[j])/(double)(m*(m-1));
       C[i][j]=C[j][i]=value;sum+=value;
     }
     for(int k=0;k<4;k++){
       int start=n*(r.d-1-k);double v=0;
       for(int j=start;j<start+n;j+=2)v+=C[r.edges[j]][r.edges[j+1]];
       cov[pos][k][0]+=v/(n/2.);cov[pos][k][1]+=(sum-v)/(n*(n-2)/2.);
     }
   }
   int L=cov.length;
   var rng=new SplittableRandom(1011177);double[][] boot=new double[4][B];
   for(int b=0;b<B;b++)for(int i=0;i<L;i++){
     int r=(i/M)*M+rng.nextInt(M);for(int k=0;k<4;k++)boot[k][b]+=(cov[r][k][0]-cov[r][k][1])*100/L/repeats[r];
   }
   try(var o=out("connected","offset_from_end,cov_pair_pp,cov_nonpair_pp,difference_pp,low95_pp,high95_pp,positive_geometries,positive_groups")){
    for(int k=0;k<4;k++){
      int plus=0,plusG=0;double a=0,b=0,x=0;
      for(int i=0;i<L;i++){
        double l=cov[i][k][0]/repeats[i],m=cov[i][k][1]/repeats[i];a+=l;b+=m;x+=l-m;
        if(l>m)plus++;if(i%M==M-1){if(x>0)plusG++;x=0;}
      }
      Arrays.sort(boot[k]);
      o.printf("%d,%.7f,%.7f,%.7f,%.7f,%.7f,%d,%d%n",k,a*100/L,b*100/L,(a-b)*100/L,boot[k][B/40],boot[k][B-1-B/40],plus,plusG);
    }
   }
 }
 public static void main(String[] args)throws Exception{
   Locale.setDefault(Locale.ROOT);Files.createDirectories(Path.of("results"));load();pairs();effects();peaks();connected();
 }
}
