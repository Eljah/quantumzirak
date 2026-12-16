package recheck;
import java.util.*;
import java.nio.file.*;
import static java.lang.Math.*;
import static recheck.Investigation.*;

public class NMR{
 record Echo(double t,double k,double f){}
 static double gamma(Echo a,Echo b){return log(a.f/b.f)/(b.t-a.t);}
 static void windows()throws Exception{
   List<Echo> early=new ArrayList<>(),late=new ArrayList<>();
   for(double[] r:read("adamantane2013.csv",true))early.add(new Echo(r[1],r[2],r[3]));
   var rows=Files.readAllLines(IN.resolve("echo_points.csv"));
   for(int i=1;i<=15;i++){
     var f=rows.get(i).split(",");var k=rows.get(i+25).split(",");
     if(!k[1].equals("K")||!f[1].equals("f")||!f[0].equals(k[0])||abs(Double.parseDouble(f[2])-Double.parseDouble(k[2]))>.0001)throw new AssertionError();
     late.add(new Echo(Double.parseDouble(f[2]),Double.parseDouble(k[3]),Double.parseDouble(f[3])));
   }
   try(var o=csv("nmr_thresholds","year,K_threshold,n_intervals,first_K_above,t_after_ms,gamma_before,gamma_after,change,gamma_upper_5pct,change_upper_5pct")){
     for(var l:List.of(early,late))for(double k:new double[]{100,300,500,800,1000,1500,2000,2500}){
       int i=0;while(l.get(i).k<k)i++;
       int n=min(i-1,l.size()-1-i);if(n<1)continue;
       Echo a=l.get(i-1-n),b=l.get(i-1),c=l.get(i),d=l.get(i+n);
       double ga=gamma(a,b),gb=gamma(c,d),v=log(1.05/.95);
       o.printf("%d,%.0f,%d,%.5f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f%n",l==early?2013:2021,k,n,c.k,d.t-c.t,ga,gb,gb-ga,gb+v/(d.t-c.t),gb-ga+v/(d.t-c.t)+v/(b.t-a.t));
     }
   }
 }
 // S50, fit log a, log(b * (pi/64)^2), log(kappa), log(2Delta) by damped least squares on F.
 static double pred(double[] p,double t,int j,double[] grad){
    double kt=exp(p[2])*t,s=exp(p[0]+kt),z=j*j*exp(p[1]+kt),b=1+s+z,u=exp(p[3]);
    double lf=-u*log(b),y=exp(lf);
    if(grad!=null){
      grad[0]=-u*y*s/b;grad[1]=-u*y*z/b;grad[2]=kt*(grad[0]+grad[1]);grad[3]=lf*y;
    }
    return y;
 }
 static double loss(double[] p,List<double[]> rows,int from,int to,double[][] h,double[] g){
   double sum=0;double[] grad=h==null?null:new double[4];
   for(int i=from;i<=to;i++){
     var r=rows.get(i);for(int j=0;j<3;j++){
       double e=r[5+j]-pred(p,r[4],j,grad);sum+=e*e;
       if(h!=null)for(int a=0;a<4;a++){
         g[a]+=grad[a]*e;for(int b=0;b<4;b++)h[a][b]+=grad[a]*grad[b];
       }
     }
   }return sum;
 }
 static double[] fit(List<double[]> rows,int from,int to){
   double best=1e90;double[] pars=null;
   for(double k:new double[]{.2,.4,.6})for(double u:new double[]{.5,1.5}){
     double[] p={log(.004),log(.004),log(k),log(u)};double lambda=.002;
     for(int iter=0;iter<160;iter++){
       double[][] h=new double[4][4];double[] g=new double[4];
       double l=loss(p,rows,from,to,h,g);
       if(l<best){pars=p.clone();best=l;}
       for(int a=0;a<4;a++)h[a][a]+=lambda*(h[a][a]+1e-9);
       double[] v=solve(h,g);double[] test=p.clone();for(int j=0;j<4;j++)test[j]+=max(-1.5,min(1.5,v[j]));
       double z=loss(test,rows,from,to,null,null);
       if(z<l){p=test;lambda=max(1e-8,lambda*.35);if(l-z<1e-17)break;}
       else {lambda*=5;if(lambda>1e9)break;}
     }
   }
   return pars;
 }
 static void li()throws Exception{
    var r=read("li.csv",true);if(r.length!=1017)throw new AssertionError();
    var map=new TreeMap<Integer,List<double[]>>();
    for(var v:r)map.computeIfAbsent((int)(100*v[0]+10*v[1]+v[2]),k->new ArrayList<>()).add(v);
    try(var out=csv("li_predictions","H,alpha,gamma,n,Jt,train,phi_index,signal,pred,residual");
        var fitOut=csv("li_fits","H,alpha,gamma,start,cut,last,a,b,kappa,delta,rmse_train,rmse_future,bias_future,largest_abs_future");
        var agg=csv("li_summary","H,start,train_fraction,points,rmse,mae,mean_signal_minus_pred,max_abs,negative_curves,median_kappa,max_F0_range");
        var ctrl=csv("li_control","H,gamma,n,F0_min,F0_max,range")){
      for(int h=1;h<=3;h++){
        int len=h==3?50:30;double fspread=0;
        for(int g=0;g<3;g++)for(int i=0;i<=len;i++){
          double[] v=new double[3];for(int a=0;a<3;a++)v[a]=map.get(h*100+a*10+g).get(i)[5];
          double lo=q(v,0),hi=q(v,1);fspread=max(fspread,hi-lo);
          ctrl.printf("%d,%d,%d,%.8f,%.8f,%.8f%n",h,g,i,lo,hi,hi-lo);
        }
        for(int start:new int[]{2,4,6})for(int fraction:new int[]{50,60,70}){
          double s=0,sa=0,ss=0,mx=0;int n=0,neg=0,cut=len*fraction/100;
          double[] kappas=new double[9];
          for(int a=0;a<3;a++)for(int g=0;g<3;g++){
             var rows=map.get(h*100+a*10+g);double[] p=fit(rows,start,cut);
             kappas[a*3+g]=exp(p[2]);double obs=0,sqerr=0,maxd=0;
             for(int i=0;i<=len;i++)for(int j=0;j<3;j++){
               double[] v=rows.get(i);double est=pred(p,v[4],j,null),e=v[5+j]-est;
               if(i>cut){n++;s+=e;sa+=abs(e);ss+=e*e;mx=max(mx,abs(e));obs+=e;sqerr+=e*e;maxd=max(maxd,abs(e));}
               if(start==4&&fraction==60)out.printf("%d,%d,%d,%d,%.7f,%s,%d,%.8f,%.8f,%.8f%n",h,a,g,i,v[4],i<start?"skip":i<=cut?"fit":"future",j,v[5+j],est,e);
             }
             if(obs<0)neg++;
             fitOut.printf("%d,%d,%d,%d,%d,%d,%.7f,%.7f,%.7f,%.7f,%.8f,%.8f,%.8f,%.8f%n",h,a,g,start,cut,len,exp(p[0]),exp(p[1])/sq(PI/64),exp(p[2]),exp(p[3])/2,sqrt(loss(p,rows,start,cut,null,null)/(3*(cut-start+1))),sqrt(sqerr/(3*(len-cut))),obs/(3*(len-cut)),maxd);
          }
          agg.printf("%d,%d,%.1f,%d,%.8f,%.8f,%.8f,%.8f,%d,%.6f,%.7f%n",h,start,fraction/100.,n,sqrt(ss/n),sa/n,s/n,mx,neg,q(kappas,.5),fspread);
        }
      }
    }
 }
 static void run()throws Exception{windows();li();}
 public static void main(String[] args)throws Exception{Locale.setDefault(Locale.ROOT);run();}
}
