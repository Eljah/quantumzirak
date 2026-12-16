package recheck;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;
import static recheck.Investigation.*;
public class Geometry{
 static boolean stable=false;
 static String suffix="";
 static final int M=50, P=3, T=2*P;
 static final String[] names={"logcost","cone","highcost20"};
 // A gate diagonal in Z makes a pair factor for two binary variables.
 // Time-like bonds represent arbitrary one-qubit rotations.
 static void link(BitSet[] g,int a,int b){g[a].set(b);g[b].set(a);}
 static double cost(int n,int h,int[] edge,int seed){
   int size=n*h;
   BitSet[] g=new BitSet[size];int[] degree=new int[size],tie=new int[size];
   for(int i=0;i<size;i++)g[i]=new BitSet(size);
   for(int i=n;i<size;i++)link(g,i,i-n);
   for(int i=0;i<size;i+=2)link(g,(i/n)*n+edge[i],(i/n)*n+edge[i+1]);
   for(int i=0;i<size;i++)degree[i]=g[i].cardinality();
   var rng=new SplittableRandom(seed*11417L+3007);
   double total=0;
   for(int l=0;l<size;l++){
     int k=size+1,u=0;
     for(int j=0;j<size;j++)if(degree[j]<=k){
       if(degree[j]<k){k=degree[j];u=0;}tie[u++]=j;
     }
     int x=tie[rng.nextInt(u)];degree[x]=size+2;
     total+=scalb(1.,k+1);
     BitSet b=g[x];
     for(int v=b.nextSetBit(0);v>=0;v=b.nextSetBit(v+1)){
       g[v].or(b);g[v].clear(v);g[v].clear(x);degree[v]=g[v].cardinality();
     }
   }
   return log(total)/L2;
 }
 static class Circuit{
   String label;int n,d,j,hits,N;int[] edges;double c,cone,first,last,bad,wrong;
   Circuit(String s,String v){
     String[] a=s.split(",");label=a[0];n=Integer.parseInt(a[1]);d=Integer.parseInt(a[2]);j=Integer.parseInt(a[3])-1;
     if(!s.substring(0,s.lastIndexOf(',')).equals(v.substring(0,v.lastIndexOf(','))))throw new AssertionError("pair");
     edges=Arrays.stream(v.split(",")[4].split(" ")).mapToInt(Integer::parseInt).toArray();
     if(edges.length!=n*d)throw new AssertionError();
     for(String y:a[4].split(" ")){N++;int x=Integer.parseInt(y);if(x==0)hits++;wrong+=x;}
     bad=1.-hits/(double)N;wrong/=n*N;
   }
   void calc(){
     double[] tries=new double[12];for(int i=0;i<tries.length;i++)tries[i]=cost(n,d/2,edges,i);
     // Two half-sample checks of algorithmic variation; all 12 estimates are independent of measurements.
     first=Arrays.stream(tries,0,6).min().getAsDouble();last=Arrays.stream(tries,6,12).min().getAsDouble();
     c=min(first,last);
     if(stable){
       double[] batches=new double[16];
       for(int l=0;l<16;l++){
          double m=1e90;for(int r=0;r<6;r++)m=min(m,cost(n,d/2,edges,6*l+r+12));batches[l]=m;
       }
       first=Arrays.stream(batches,0,8).average().getAsDouble();last=Arrays.stream(batches,8,16).average().getAsDouble();c=(first+last)/2;
     }
     long[] lights=new long[n];for(int i=0;i<n;i++)lights[i]=1L<<i;
     for(int i=0;i<n*d/2;i+=2){
       int a=edges[i],b=edges[i+1];lights[a]=lights[b]=lights[a]|lights[b];
       cone+=2*Long.bitCount(lights[a]);
     }
     cone/=n*(d/2.);
   }
 }
 static class Block{
    Circuit[] cells=new Circuit[M];
    double[][] X=new double[P][M],Y=new double[2][M];
    double[] slopes=new double[T],var=new double[T],xx=new double[P];int n,d,N,correct;
    void ready(){
      double[] cs=Arrays.stream(cells).mapToDouble(a->a.c).toArray();
      double cut=q(cs,.8);
      n=cells[0].n;d=cells[0].d;
      for(int i=0;i<M;i++){
        Circuit v=cells[i];N+=v.N;correct+=v.hits;
        if(v.N!=cells[0].N)throw new AssertionError();
        X[0][i]=v.c;X[1][i]=v.cone;X[2][i]=v.c>cut?1:0;
        Y[0][i]=v.bad;Y[1][i]=v.wrong;
      }
      for(double[] row:Y){double mean=avg(row);for(int i=0;i<M;i++)row[i]-=mean;}
      for(int k=0;k<P;k++){
        double[] r=X[k];double mu=avg(r),s=k==2?1:sd(r);if(s==0)throw new AssertionError();
        for(int i=0;i<M;i++)r[i]=(r[i]-mu)/s;
        xx[k]=dot(r,r);if(xx[k]<1e-6)throw new AssertionError();
        for(int j=0;j<2;j++){
          int z=2*k+j;slopes[z]=dot(r,Y[j])/xx[k];var[z]=sq(sd(Y[j]))/xx[k];
        }
      }
    }
 }
 // Partial regression controlling each proxy for the other, independent slopes for each n,d.
 static void joint(Block[] blocks)throws IOException{
  try(var out=csv("h2_joint"+suffix,"predictor,response,adjusted_effect_pp,low95_pp,high95_pp,positive_groups,leave1_min,leave1_max,mean_correlation,split_reliability")){
   for(int k=0;k<2;k++)for(int j=0;j<2;j++){
     double[] effects=new double[blocks.length];double vv=0,rho=0,rel=0;int g=0,positive=0;
     for(Block b:blocks){
       double[] x=b.X[k],y=b.Y[j],z=b.X[1-k];
       double r=dot(x,z)/(M-1);rho+=r;
       double[] first=Arrays.stream(b.cells).mapToDouble(t->t.first).toArray(),last=Arrays.stream(b.cells).mapToDouble(t->t.last).toArray();
       rel+=(dot(first,last)-M*avg(first)*avg(last))/((M-1)*sd(first)*sd(last));
       double den=(M-1)*(1-r*r);
       double bx=(dot(x,y)-r*dot(z,y))/den,bz=(dot(z,y)-r*dot(x,y))/den;
       effects[g++]=bx;if(bx>0)positive++;
       for(int i=0;i<M;i++){
         double resid=y[i]-x[i]*bx-z[i]*bz;
         double hat=1./M+(sq(x[i])+sq(z[i])-2*r*x[i]*z[i])/den;
         vv+=sq((x[i]-r*z[i])/den*resid/(1-hat));
       }
     }
     double mu=100*avg(effects),err=196*sqrt(vv)/g;
     out.printf("%s,%s,%.7f,%.7f,%.7f,%d,%.7f,%.7f,%.6f,%.6f%n",names[k],j==0?"failure":"wrong_bit",mu,mu-err,mu+err,positive,100*(sum(effects)-q(effects,1))/(g-1),100*(sum(effects)-q(effects,0))/(g-1),rho/g,rel/g);
   }
  }
 }
 static void compute()throws Exception{
   var a=Files.readAllLines(IN.resolve("h2_distances.csv"));var v=Files.readAllLines(IN.resolve("h2_edges.csv"));
   var list=new ArrayList<Circuit>();var map=new TreeMap<String,Block>();HashSet<String> unique=new HashSet<>();
   for(int i=1;i<a.size();i++){
      var r=new Circuit(a.get(i),v.get(i));
      String ident=a.get(i).substring(a.get(i).indexOf(','))+v.get(i).substring(v.get(i).lastIndexOf(','));
      if(!unique.add(ident)){
        if(!r.label.equals("N_scan_depth12")||r.n!=56||r.d!=12)throw new AssertionError();continue;
      }
      if(r.n==40 && r.d==12 && r.label.equals("N_scan_depth12")){
         Circuit other=map.get("N40_verification-40-12").cells[r.j];
         if(!Arrays.equals(other.edges,r.edges)||other.N!=r.N)throw new AssertionError("pair mismatch");
         other.label="N40_both";other.wrong=(other.wrong+r.wrong)/2;other.hits+=r.hits;other.N+=r.N;other.bad=1.-other.hits/(double)other.N;
         continue;
      }
      list.add(r);var s=map.computeIfAbsent(r.label+"-"+r.n+"-"+r.d,k->new Block());s.cells[r.j]=r;
   }
   if(list.size()!=950||map.size()!=19||list.stream().mapToInt(x->x.N).sum()!=24000)throw new AssertionError("duplicate");
   list.parallelStream().forEach(Circuit::calc);
   var groups=map.values().toArray(Block[]::new);for(Block s:groups)s.ready();joint(groups);
   try(var out=csv("h2_circuits"+suffix,"series,n,d,id,shots,returns,F,wrong_fraction,cost_log2,halfA_log2,halfB_log2,cone")){
     for(Circuit r:list)out.printf("%s,%d,%d,%d,%d,%d,%.6f,%.8f,%.6f,%.6f,%.6f,%.7f%n",r.label,r.n,r.d,r.j+1,r.N,r.hits,1-r.bad,r.wrong,r.c,r.first,r.last,r.cone);
   }
   try(var out=csv("h2_groups"+suffix,"series,n,d,shots,returns,F,cost_p10,cost_p90,logcost_sd,cone_sd,cost_effect,cone_effect,upper20_effect")){
     for(Block b:groups){
       double[] c=Arrays.stream(b.cells).mapToDouble(z->z.c).toArray();
       out.printf("%s,%d,%d,%d,%d,%.7f,%.6f,%.6f,%.6f,%.6f,%.7f,%.7f,%.7f%n",b.cells[0].label,b.n,b.d,b.N,b.correct,b.correct/(double)b.N,q(c,.1),q(c,.9),sd(c),sd(Arrays.stream(b.cells).mapToDouble(z->z.cone).toArray()),b.slopes[0],b.slopes[2],b.slopes[4]);
     }
   }
   // Conditional randomization at fixed series, n, depth. Two-sided max statistic over six tests.
   double[] beta=new double[T],s=new double[T];int[] exceed=new int[T],global=new int[T];
   for(Block b:groups)for(int j=0;j<T;j++){beta[j]+=b.slopes[j];s[j]+=b.var[j];}
   for(int j=0;j<T;j++)s[j]=sqrt(s[j]);
   var rng=new SplittableRandom(16122026);
   int[] id=new int[M];for(int i=0;i<M;i++)id[i]=i;
   double[] maxima=new double[R];
   for(int r=0;r<R;r++){
     double[] z=new double[T];
     for(Block b:groups){
       for(int j=M-1;j>0;j--){int k=rng.nextInt(j+1);int t=id[k];id[k]=id[j];id[j]=t;}
       for(int k=0;k<P;k++){
         double a0=0,a1=0;
         for(int j=0;j<M;j++){
           double t=b.X[k][j];a0+=t*b.Y[0][id[j]];a1+=t*b.Y[1][id[j]];
         }
         z[2*k]+=a0/b.xx[k];z[2*k+1]+=a1/b.xx[k];
       }
     }
     for(int j=0;j<T;j++){
       if(abs(z[j])>=abs(beta[j])-1e-13)exceed[j]++;
       maxima[r]=max(maxima[r],abs(z[j])/s[j]);
     }
     for(int j=0;j<T;j++)if(maxima[r]>=abs(beta[j])/s[j]-1e-13)global[j]++;
   }
   double q95=q(maxima,.95);
   try(var out=csv("h2_tests"+suffix,"predictor,response,estimate_pp,se_null_pp,p_two_sided,p_max6,model_low95_pp,model_high95_pp,null_max6_halfwidth_pp,excluding_d24_pp")){
     for(int j=0;j<T;j++){
       double xc=0,vv=0;int g=0;
       for(Block b:groups){
         if(b.d!=24){xc+=b.slopes[j];g++;}
         int k=j/2;
         for(int i=0;i<M;i++){
            double x=b.X[k][i],y=b.Y[j%2][i],e=y-b.slopes[j]*x;
            vv+=sq(x*e/b.xx[k]/(1-1./M-x*x/b.xx[k]));
         }
       }
       double scale=100./groups.length;
       out.printf("%s,%s,%.7f,%.7f,%.6f,%.6f,%.7f,%.7f,%.7f,%.7f%n",names[j/2],j%2==0?"failure":"wrong_bit",scale*beta[j],scale*s[j],(exceed[j]+1.)/(R+1),(global[j]+1.)/(R+1),scale*(beta[j]-1.96*sqrt(vv)),scale*(beta[j]+1.96*sqrt(vv)),scale*q95*s[j],100*xc/g);
     }
   }
 }
 static void both()throws Exception{
   stable=false;suffix="";compute();stable=true;suffix="_stable";compute();
 }
 public static void main(String[] x)throws Exception{Locale.setDefault(Locale.ROOT);both();}
}
