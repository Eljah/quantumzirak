package recheck;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.*;
import static java.lang.Math.*;

public class Investigation {
 static final Path IN=Path.of("data"), OUT=Path.of("results");
 static final double L2=log(2);
 static PrintWriter csv(String name,String header)throws IOException{
   var w=new PrintWriter(Files.newBufferedWriter(OUT.resolve(name+".csv")));
   w.println(header);return w;
 }
 static double sq(double x){return x*x;}
 static double sum(double[] a){double s=0;for(double v:a)s+=v;return s;}
 static double avg(double[] a){return sum(a)/a.length;}
 static double dot(double[] a,double[] b){double s=0;for(int i=0;i<a.length;i++)s+=a[i]*b[i];return s;}
 static double sd(double[] a){double m=avg(a),s=0;for(double v:a)s+=sq(v-m);return sqrt(s/(a.length-1));}
 static double q(double[] a,double p){
   double[] v=a.clone();Arrays.sort(v);double x=p*(a.length-1);
   int j=(int)x;return v[j]+(x-j)*(v[min(j+1,v.length-1)]-v[j]);
 }
 static double[] nums(String line){String[] a=line.split(",");double[] z=new double[a.length];
   for(int i=0;i<z.length;i++)z[i]=switch(a[i].trim()){case "nan"->Double.NaN;case "inf"->Double.POSITIVE_INFINITY;case "-inf"->Double.NEGATIVE_INFINITY;default->Double.parseDouble(a[i]);};return z;}
 static double[][] read(String name,boolean head)throws IOException{
   try(InputStream f=Files.newInputStream(IN.resolve(name));var r=new BufferedReader(new InputStreamReader(name.endsWith(".gz")?new GZIPInputStream(f):f))){
     return r.lines().skip(head?1:0).filter(s->!s.isBlank()).map(Investigation::nums).toArray(double[][]::new);
   }
 }
 static double[] solve(double[][] a,double[] b) {
   int n=b.length;
   for(int i=0;i<n;i++){
     int k=i;for(int j=i+1;j<n;j++)if(abs(a[j][i])>abs(a[k][i]))k=j;
     double[] r=a[k];a[k]=a[i];a[i]=r;
     double v=b[k];b[k]=b[i];b[i]=v;double d=a[i][i];
     if(abs(d)<1e-19)throw new ArithmeticException("rank");
     for(int j=i;j<n;j++)a[i][j]/=d;b[i]/=d;
     for(int j=0;j<n;j++)if(j!=i){
       double f=a[j][i];for(int c=i;c<n;c++)a[j][c]-=f*a[i][c];b[j]-=f*b[i];
     }
   }
   return b;
 }
 // One row of (X'WX)^-1 X'W. Columns as input arrays.
 static double[] operator(double[] w,int target,double[]... x) {
   int n=w.length,m=x.length;double[][] G=new double[m][m];double[] b=new double[m];b[target]=1;
   for(int j=0;j<m;j++)for(int k=0;k<m;k++)for(int i=0;i<n;i++)G[j][k]+=w[i]*x[j][i]*x[k][i];
   double[] a=solve(G,b),p=new double[n];
   for(int i=0;i<n;i++)for(int j=0;j<m;j++)p[i]+=a[j]*x[j][i]*w[i];return p;
 }
 static final int D=11,R=30000;
 static double[] one=new double[D],d=new double[D],depth2=new double[D],lp=new double[D],weights=new double[D],se=new double[D];
 static int[][] hits=new int[D][100],dist=new int[D][99];
 static int[] shots=new int[D];
 static double[] trend(double[] w,int cut,double at){
   double[] sw=w.clone();Arrays.fill(sw,cut,D,0);
   double[] a=operator(sw,0,one,d),b=operator(sw,1,one,d);
   for(int i=0;i<D;i++)a[i]+=at*b[i];return a;
 }
 static double std(double[] a){double s=0;for(int i=0;i<D;i++)s+=sq(se[i]*a[i]);return sqrt(s);}
 static double[] normalWeights(int cut){
   double[] w=new double[D];for(int i=0;i<cut;i++)w[i]=shots[i];
   for(int it=0;it<15;it++){
     double a=dot(trend(w,cut,0),lp),b=dot(trend(w,cut,1),lp)-a;
     for(int i=0;i<cut;i++){double p=exp(a+b*d[i]);w[i]=shots[i]*p/(1-p);}
   }return w;
 }
 record Test(String type,int threshold,double[] op,double coeff,double sigma,double score){}
 static List<Test> scan(boolean quadratic){
   List<Test> all=new ArrayList<>();
   for(int k=8;k<=24;k+=2)for(String type:new String[]{"step","slope"}){
     if(k==24&&type.equals("slope"))continue;
     double[] h=new double[D];for(int i=0;i<D;i++)if(d[i]>k)h[i]=type.equals("step")?-1:-(d[i]-k)/(26-k);
     double[] a=quadratic?operator(weights,3,one,d,depth2,h):operator(weights,2,one,d,h);
     double c=dot(a,lp),s=std(a);all.add(new Test(type,k,a,c,s,c/s));
   }return all;
 }
 static double[] rankings(List<Test> tests,double[][] delta,String tag)throws IOException{
   double[] maxes=new double[R],lows=new double[R];int[] wins=new int[tests.size()];
   for(int b=0;b<R;b++){
     double m=-1e99,l=-1e99;int t=0;
     for(Test s:tests){
       double z=dot(s.op,delta[b])/s.sigma;
       if(z>=s.score)wins[t]++;t++;
       m=max(m,z);l=max(l,-z);
     }maxes[b]=m;lows[b]=l;
   }
   double crit=q(lows,.95);
   try(var out=csv("scan_"+tag,"shape,after_depth,loss_log26,se_log,z,p_local,p_adjusted,loss_fraction26,simultaneous_upper95_fraction26")){
     int j=0;
     for(Test s:tests){
       int w=0;for(double v:maxes)if(v>=s.score)w++;
       out.printf("%s,%d,%.8f,%.8f,%.7f,%.6f,%.6f,%.7f,%.7f%n",s.type,s.threshold,s.coeff,s.sigma,s.score,(wins[j++]+1.)/(R+1),(w+1.)/(R+1),1-exp(-s.coeff),1-exp(-max(0,s.coeff+crit*s.sigma)));
     }
   }
   var best=tests.stream().max(Comparator.comparingDouble(Test::score)).orElseThrow();
   System.out.printf("best %s %s after %d z=%.3f scan p=%.5f crit=%.3f%n",tag,best.type,best.threshold,best.score,(1.+Arrays.stream(maxes).filter(x->x>=best.score).count())/(R+1),crit);
   return maxes;
 }
 static double binTail(int n,int h){double b=pow(.5,n),s=0;for(int i=0;i<=n;i++){if(i>=h)s+=b;b*=(n-i)/(i+1.0);}return s;}
 // One-sided upper confidence limit for a zero count at all inspected depths and cutoffs.
 static void helios()throws IOException{
   int lines=0;boolean[][] seen=new boolean[D][100];
   for(String l:Files.readAllLines(IN.resolve("distances.csv"))){
     if(l.startsWith("depth"))continue;
     String[] a=l.split(",");int k=(Integer.parseInt(a[0])-6)/2,j=Integer.parseInt(a[1])-1;
     if(seen[k][j])throw new AssertionError();seen[k][j]=true;lines++;
     for(String v:a[2].split(" ")){int h=Integer.parseInt(v);dist[k][h]++;if(h==0)hits[k][j]++;shots[k]++;}
   }
   if(lines!=1100||Arrays.stream(shots).sum()!=17000)throw new AssertionError("raw counts");
   for(int i=0;i<D;i++){
     one[i]=1;d[i]=6+2*i;depth2[i]=sq(d[i]-16);
     double[] f=new double[100];for(int j=0;j<100;j++)f[j]=100.*hits[i][j]/shots[i];
     lp[i]=log(avg(f));se[i]=sd(f)/10/avg(f);
   }
   weights=normalWeights(D);
   double[][] delta=new double[R][D];SplittableRandom rng=new SplittableRandom(20261216);
   for(int b=0;b<R;b++)for(int i=0;i<D;i++){
     int count=0;for(int j=0;j<100;j++)count+=hits[i][rng.nextInt(100)];
     // Influence on log survival, centered at the observed survival.
     delta[b][i]=(count/(double)dist[i][0]-1)*sqrt(100./99);
   }
   double a=dot(trend(weights,D,0),lp),s=dot(trend(weights,D,1),lp)-a;
   System.out.printf("gate model pSPAM=%g epsilon=%g decay=%g%n",1-exp((a+1.12*s)/98),.8*(1-exp(s/49)), -s);
   rankings(scan(false),delta,"exponential");rankings(scan(true),delta,"curved");
   try(var out=csv("helios","depth,forward_depth,shots,returns,F,se_circuit,fit,prediction_train_le22,mean_hamming,max_hamming,tail40,tail49,log10flops_W30_forward,log10flops_unsliced_forward");
       var h=csv("hamming","depth,wrong_bits,shots,probability");
       var u=csv("mixture","depth,threshold,no_event,prob_uniform_tail,upper95_single_iid,upper95_bonferroni_iid,upper95_bonferroni_circuits")){
     double[][] cost=read("helios_costs.csv",true);
     for(int i=0;i<D;i++){
       int n=shots[i],m=0,n40=0,n49=0,hi=0;
       for(int j=0;j<99;j++){
         int v=dist[i][j];m+=j*v;if(v>0)hi=j;if(j>=40)n40+=v;if(j>=49)n49+=v;
         h.printf("%.0f,%d,%d,%.8f%n",d[i],j,v,v/(double)n);
       }
       for(int j=1;j<=98;j++)if(j>hi){
         double tail=binTail(98,j);
         u.printf("%.0f,%d,1,%.10g,%.9g,%.9g,%.9g%n",d[i],j,tail,min(1,-expm1(log(.05)/n)/tail),min(1,-expm1(log(.05/(98*D))/n)/tail),min(1,-expm1(log(.05/(98*D))/100)/tail));
       }
       String tn=",";
       if(d[i]%4==0){
         double[] a1=new double[5],a2=new double[5];int l=0;
         for(double[] row:cost)if(row[0]==d[i]/2){a1[l]=row[2];a2[l++]=row[5];}
         if(l!=5)throw new AssertionError();
         tn=String.format("%.6f,%.6f",q(a1,.5)+log10(8),q(a2,.5)+log10(8));
       }
       double f=exp(lp[i]);
       out.printf("%.0f,%.0f,%d,%d,%.8f,%.8f,%.8f,%.8f,%.6f,%d,%d,%d,%s%n",d[i],d[i]/2,n,dist[i][0],f,f*se[i],exp(a+s*d[i]),exp(dot(trend(normalWeights(9),9,d[i]),lp)),m/(double)n,hi,n40,n49,tn);
     }
   }
   try(var out=csv("holdout","max_depth_training,target,predicted,observed,ratio,low95,high95")){
     for(int k=6;k<=10;k++)for(int i=k;i<D;i++){
       double[] op=trend(normalWeights(k),k,d[i]);double prediction=exp(dot(op,lp));op[i]-=1;
       double[] dev=new double[R];for(int t=0;t<R;t++)dev[t]=dot(op,delta[t]);
       double ratio=exp(lp[i])/prediction;
       out.printf("%.0f,%.0f,%.8f,%.8f,%.8f,%.8f,%.8f%n",d[k-1],d[i],prediction,exp(lp[i]),ratio,ratio*exp(q(dev,.025)),ratio*exp(q(dev,.975)));
     }
   }
 }
 // Explore independent depth-specific offsets in log F, and the endpoint's leverage.
 static void sensitivity()throws IOException{
   double[] se0=se.clone();double[] saved=weights.clone();
   try(var w=csv("sensitivity","log_sd,hypothesis,best_after,max_z,global_p,loss_at26,chi2_df9")){
     for(double tau:new double[]{0,.02,.03,.04,.05,.06,.07,.08,.10,.12,.15}){
       for(int i=0;i<D;i++)se[i]=hypot(se0[i],tau);
       var all=scan(false);var top=all.stream().max(Comparator.comparingDouble(Test::score)).orElseThrow();
       var rng=new Random(43327);int win=0;double[] v=new double[D];
       for(int b=0;b<R;b++){
         for(int i=0;i<D;i++)v[i]=rng.nextGaussian()*se[i];
         for(Test test:all)if(dot(test.op,v)/test.sigma>=top.score){win++;break;}
       }
       double[] wls=new double[D];for(int i=0;i<D;i++)wls[i]=1/sq(se[i]);
       double chi=0;for(int i=0;i<D;i++)chi+=sq((lp[i]-dot(trend(wls,D,d[i]),lp))/se[i]);
       w.printf("%.3f,%s,%d,%.6f,%.7f,%.7f,%.5f%n",tau,top.type,top.threshold,top.score,(win+1.)/(R+1),1-exp(-top.coeff),chi);
     }
   }
   se=se0;
   try(var w=csv("jackknife","removed_depth,after22_z,after22_loss26,best_type,best_threshold,max_z")){
     for(int i=0;i<D;i++){
       weights=saved.clone();weights[i]=0;
       var all=new ArrayList<Test>();
       for(int k=8;k<=22;k+=2)for(String t:new String[]{"step","slope"}){
         if(i==0&&k==8&&t.equals("slope"))continue;
         double[] h=new double[D];for(int j=0;j<D;j++)if(d[j]>k)h[j]=t.equals("step")?-1:-(d[j]-k)/(26-k);
         double[] a=operator(weights,2,one,d,h);double b=dot(a,lp);
         all.add(new Test(t,k,a,b,std(a),b/std(a)));
       }
       var best=all.stream().max(Comparator.comparingDouble(Test::score)).orElseThrow();
       var after=all.get(all.size()-1);w.printf("%.0f,%.6f,%.6f,%s,%d,%.6f%n",d[i],after.score,1-exp(-after.coeff),best.type,best.threshold,best.score);
     }
   }
   weights=saved;
   try(var w=csv("subsets","group,depth,shots,hits,F,pred_from_depths_le22,ratio")){
     for(int k=0;k<4;k++){
       double[] y=new double[D];int[] n=new int[D];
       for(int i=0;i<D;i++){
         for(int j=0;j<100;j++)if(k<2?j%2==k:j/50==k-2)n[i]+=hits[i][j];
         y[i]=log(2.*n[i]/shots[i]);
       }
       for(int i=0;i<D;i++){
         double p=dot(trend(normalWeights(9),9,d[i]),y);
         w.printf("%s,%.0f,%d,%d,%.7f,%.7f,%.7f%n",new String[]{"odd","even","first50","last50"}[k],d[i],shots[i]/2,n[i],exp(y[i]),exp(p),exp(y[i]-p));
       }
     }
   }
 }
 static double[] cliffordFit(double[] f){
   double[][] x=new double[12][3];
   for(int i=0;i<12;i++){x[i][0]=1;x[i][1]=2*(1+i%4);x[i][2]=x[i][1]*8*(i/4);}
   double[] p={-.05,-.1,-.004};
   for(int iter=0;iter<14;iter++){
     double[][] a=new double[3][3];double[] b=new double[3];
     for(int i=0;i<12;i++){
       double u=exp(dot(x[i],p));
       for(int j=0;j<3;j++){b[j]+=(f[i]-u)*x[i][j]*u;for(int k=0;k<3;k++)a[j][k]+=x[i][j]*x[i][k]*sq(u);}
     }
     double[] z=solve(a,b);for(int j=0;j<3;j++)p[j]+=z[j];if(dot(z,z)<1e-22)break;
   }
   return new double[]{exp(p[0]),.8*(1-exp(p[1]/49)),(1-exp(p[2]))/1.5};
 }
 static double instrument(double depth,double spam,double eps){
   return pow(1-spam,98)*pow(1-1.25*eps,49*(depth-1.12));
 }
 static void calibration()throws IOException{
   double[][] m=new double[12][10];double[] f=new double[12];
   for(double[] z:read("helios_rb.csv",true)){
     int i=(int)(z[0]/8*4+z[1]/2-1);m[i][(int)z[2]]=2*z[3]/z[4]-1;f[i]+=m[i][(int)z[2]]/10;
   }
   double[] p=cliffordFit(f);
   var rng=new Random(4321);double[][] samples=new double[3][10000];
   for(int b=0;b<10000;b++){
     double[] x=new double[12];for(int i=0;i<12;i++)for(int j=0;j<10;j++)x[i]+=m[i][rng.nextInt(10)]/10;
     double[] pp=cliffordFit(x);for(int j=0;j<3;j++)samples[j][b]=pp[j];
   }
   try(var out=csv("clifford","parameter,estimate,bootstrap_p025,bootstrap_p975")){
     for(int j=0;j<3;j++)out.printf("%s,%.9g,%.9g,%.9g%n",new String[]{"A","eps_2Q","eps_MCMR"}[j],p[j],q(samples[j],.025),q(samples[j],.975));
   }
   try(var out=csv("calibration","depth,F,implied_eps_at_spam033,component_prediction,propagated_se_prediction,mean_shift_z,clifford_eps_scenario")){
     for(int i=0;i<D;i++){
       double a=.00033,e=.0022,N=49*(d[i]-1.12),F=exp(lp[i]),pr=instrument(d[i],a,e);
       double eps=.8*(-expm1((lp[i]-98*log1p(-a))/N));
       double err=pr*hypot(98*.00005/(1-a),N*1.25*.0001/(1-1.25*e));
       out.printf("%.0f,%.7g,%.8g,%.8g,%.8g,%.6f,%.7g%n",d[i],F,eps,pr,err,(F-pr)/hypot(F*se[i],err),instrument(d[i],a,p[1]));
     }
   }
 }
 // X-field rotation followed by Clifford ZZ. M2 is for the first ideal step only.
 static double magic(double x){return -127*log1p(-.25*sq(sin(2*x)))/L2;}
 static TreeMap<Double,double[]> mapped(String name)throws IOException{
   var m=new TreeMap<Double,double[]>();for(double[] a:read("fig3a_"+name,false))m.put(rint(a[0]*1e6)/1e6,a);return m;
 }
 static double intercept(double[] y,boolean logs,int subset){
   double[] gain={1,1.2,1.6};double sx=0,sy=0,sxy=0,sxx=0,n=0;
   for(int i=0;i<3;i++)if(i!=subset){
     double z=logs?log(y[i]):y[i];sx+=gain[i];sy+=z;sxy+=gain[i]*z;sxx+=sq(gain[i]);n++;
   }
   double x=(sxx*sy-sx*sxy)/(n*sxx-sq(sx));return logs?exp(x):x;
 }
 static final String[] methods={"gain1","gain1.2","gain1.6","ZNE_IBM","linear_mean","exp_mean","exp_1_1.2","exp_1_1.6","exp_1.2_1.6"};
 static double[][] mag(double[] u,double[] m,int B){
   double[][] ans=new double[B][methods.length];
   for(int b=0;b<B;b++){
     double[] v=ans[b];
     for(int k=0;k<127;k++){
       for(int l=0;l<3;l++)v[l]+=u[1+(3*k+l)*B+b]/127;
       int j=1+4*(k*B+b);double t=u[1+3*k*B+b];
       if(m[j+1]<.5)t=m[j];if(m[j+3]<.5)t=m[j+2];v[3]+=t/127;
     }
     v[4]=intercept(v,false,-1);v[5]=intercept(v,true,-1);
     for(int j=0;j<3;j++)v[6+j]=intercept(v,true,2-j);
   }return ans;
 }
 static void ibm()throws IOException{
   var e=mapped("exact.txt");var u=mapped("experiment_unmit.txt");var m=mapped("experiment_mit.txt");
   var ub=mapped("bootstrap_unmit.txt.gz");var mb=mapped("bootstrap_mit.txt.gz");
   double[] base=null;double[][] b0=null;int B=100;
   try(var out=csv("ibm","theta,magic_first_step_bits,ideal,method,observed,bootstrap_sd,abs_residual,ratio_to_ideal,ratio_to_theta0,relative_low95,relative_high95")){
     for(var t:u.keySet()){
       double ideal=e.get(t)[1];var v=mag(u.get(t),m.get(t),1)[0];var b=mag(ub.get(t),mb.get(t),B);
       if(t==0){base=v;b0=b;}
       for(int j=0;j<methods.length;j++){
         double[] boot=new double[B];for(int i=0;i<B;i++)boot[i]=b[i][j];
         if(!Double.isFinite(v[j]))continue;
         out.printf("%.5f,%.7f,%.9f,%s,%.8f,%.8f,%.8f,",t,magic(t),ideal,methods[j],v[j],sd(boot),v[j]-ideal);
         if(ideal<.1)out.println(",,,");
         else{
           double[] norm=new double[B*B];
           for(int i=0;i<B;i++)for(int k=0;k<B;k++)norm[i*B+k]=t==0?1:b[i][j]/(ideal*b0[k][j]);
           out.printf("%.8f,%.8f,%.8f,%.8f%n",v[j]/ideal,v[j]/(ideal*base[j]),q(norm,.025),q(norm,.975));
         }
       }
     }
   }
 }
 public static void main(String[] args)throws Exception{
   Locale.setDefault(Locale.ROOT);Files.createDirectories(OUT);helios();sensitivity();calibration();ibm();NMR.run();Geometry.both();
 }
}
