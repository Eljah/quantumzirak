package rotor;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;

/** Processed glycine spectra. No raw rotor trigger is inferred. */
public final class Fid {
    private static List<double[]> read(String name) throws IOException {
        return Files.readAllLines(Path.of("data/fid_"+name+".csv")).stream().skip(1)
                .map(r->Arrays.stream(r.split(",")).mapToDouble(Double::parseDouble).toArray()).toList();
    }
    private static PrintWriter out(String name,String header) throws IOException {
        var p=new PrintWriter(Files.newBufferedWriter(Path.of("results/fid_"+name+".csv")));
        p.println(header);return p;
    }
    private record Quadrature(double[] x,double[] w) {}
    private static Quadrature legendre(int n) {
        double[] x=new double[n],w=new double[n];
        for(int j=0;j<n;j++){
            double u=cos(PI*(j+.75)/(n+.5)),d=0;
            for(int t=0;t<20;t++){
                double h=1,v=u;
                for(int k=2;k<=n;k++){
                    double z=((2*k-1)*u*v-(k-1)*h)/k;h=v;v=z;
                }
                d=n*(h-u*v)/(1-u*u);u-=v/d;if(abs(v/d)<1e-15)break;
            }
            x[j]=u;w[j]=2/((1-u*u)*d*d);
        }
        return new Quadrature(x,w);
    }
    private static final class StaticFit {
        final double[] x,y,model;
        final Quadrature q=legendre(320);
        double baseline,scale;
        StaticFit(List<double[]> t){
            x=t.stream().mapToDouble(r->r[0]).toArray();y=t.stream().mapToDouble(r->r[1]).toArray();
            model=new double[x.length];
        }
        // Powder Lorentzian with analytic integration over azimuth.
        double cost(double[] p) {
            Arrays.fill(model,0);
            double h=p[3],sum=0,sum2=0,sxy=0,sy=0;
            for(int j=0;j<q.x.length;j++){
                double z=(q.x[j]+1)*(q.x[j]+1)/4;
                double a=p[0]*(1-z)+p[2]*z,b=p[1]*(1-z)+p[2]*z;
                for(int i=0;i<x.length;i++){
                    double re=(x[i]-a)*(x[i]-b)-h*h,im=(2*x[i]-a-b)*h;
                    double mod2=re*re+im*im;
                    model[i]+=.5*q.w[j]*sqrt(max(0,(sqrt(mod2)-re)/(2*mod2)));
                }
            }
            for(int i=0;i<x.length;i++){sum+=model[i];sum2+=model[i]*model[i];sy+=y[i];sxy+=y[i]*model[i];}
            scale=(sxy-sum*sy/x.length)/(sum2-sum*sum/x.length);
            baseline=(sy-scale*sum)/x.length;
            double rss=0;
            for(int i=0;i<x.length;i++){
                model[i]=baseline+scale*model[i];double r=model[i]-y[i];rss+=r*r;
            }
            return rss;
        }
        double[] fit() {
            double[] p={243,181,106,2};
            double best=cost(p);
            for(double step=1;step>=.00001;step/=2){
                boolean improved=true;
                while(improved){
                    improved=false;
                    for(int j=0;j<4;j++){
                        double start=p[j],choice=start;
                        for(int sign:new int[]{-1,1}){
                            p[j]=start+step*sign;if(p[3]<=0)continue;
                            double c=cost(p);
                            if(c<best){best=c;choice=p[j];improved=true;}
                        }
                        p[j]=choice;
                    }
                }
            }
            return p;
        }
    }
    private static double prod(double[] u,double[] v,double[] d){
        return u[0]*v[0]*d[0]+u[1]*v[1]*d[1]+u[2]*v[2]*d[2];
    }
    // Fourier powers of a phase-modulated single-spin signal, isotropic orientation average.
    private static double[] csa(double[] p,double factor,int order){
        double[] d=Arrays.copyOf(p,3);
        double iso=(d[0]+d[1]+d[2])/3;
        for(int j=0;j<3;j++)d[j]=(d[j]-iso)*factor;
        Quadrature q=legendre(order);
        int M=2*order,N=96;
        double[][] co=new double[13][N],si=new double[13][N];
        for(int l=0;l<13;l++)for(int k=0;k<N;k++){
            co[l][k]=cos(2*PI*k*(l-6)/N);si[l][k]=sin(2*PI*k*(l-6)/N);
        }
        double[] weights=new double[13],sr=new double[N],cr=new double[N];
        for(int i=0;i<order;i++)for(int j=0;j<M;j++){
            double z=q.x[i],r=sqrt(1-z*z),a=2*PI*j/M,c=cos(a),s=sin(a);
            double[] axis={r*c,r*s,z},e={z*c,z*s,-r},f={-s,c,0};
            double a1=2*sqrt(2)/3*prod(axis,e,d),b1=2*sqrt(2)/3*prod(axis,f,d);
            double a2=(prod(e,e,d)-prod(f,f,d))/3,b2=2*prod(e,f,d)/3;
            for(int k=0;k<N;k++){
                double phase=a1*si[7][k]-b1*co[7][k]+.5*(a2*si[8][k]-b2*co[8][k]);
                cr[k]=cos(phase);sr[k]=sin(phase);
            }
            for(int l=0;l<13;l++){
                double re=0,im=0;
                for(int k=0;k<N;k++){
                    re+=cr[k]*co[l][k]+sr[k]*si[l][k];im+=sr[k]*co[l][k]-cr[k]*si[l][k];
                }
                weights[l]+=q.w[i]*(re*re+im*im)/(2*M*N*N);
            }
        }
        return weights;
    }
    public static void run() throws IOException {
        Files.createDirectories(Path.of("results"));
        var fit=new StaticFit(read("static"));
        var params=fit.fit();
        double rss=fit.cost(params),mean=Arrays.stream(fit.y).average().orElseThrow();
        double sst=Arrays.stream(fit.y).map(v->(v-mean)*(v-mean)).sum();
        try(var o=out("static","d1_ppm,d2_ppm,d3_ppm,HWHM_ppm,scale,baseline,rss,r2")){
            o.printf(Locale.ROOT,"%.9f,%.9f,%.9f,%.9f,%.11f,%.11f,%.11f,%.11f%n",params[0],params[1],params[2],params[3],fit.scale,fit.baseline,rss,1-rss/sst);
        }
        var meta=read("meta").get(0);
        double[] peaks=new double[13],maxima=new double[13];Arrays.fill(maxima,-Double.MAX_VALUE);
        int[] widths={300,100,200,400};
        double[][] areas=new double[widths.length][13];
        for(double[] r:read("bins")){
            int i=(int)r[0]+6;
            for(int j=0;j<widths.length;j++)if(r[1]>=-widths[j]&&r[1]<widths[j]){
                areas[j][i]+=r[5];
                if(j==0&&r[4]>maxima[i]){maxima[i]=r[4];peaks[i]=r[3];}
            }
        }
        double f=0,step=0,err=0,err1000=0,maxerr=0;
        for(int k=-2;k<=2;k++){f+=peaks[k+6]/5;step+=k*peaks[k+6]/10;}
        for(int k:new int[]{-4,-3,3,4}){
            double r=peaks[k+6]-f-k*step;err+=r*r;maxerr=max(maxerr,abs(r));
            err1000+=pow(peaks[k+6]-f-k*1000,2);
        }
        try(var o=out("comb","center_Hz,center_ppm,step_Hz,target_rmse_Hz,max_abs_Hz,nominal1000_rmse_Hz")){
            o.printf(Locale.ROOT,"%.10f,%.10f,%.10f,%.10f,%.10f,%.10f%n",f,f/meta[0],step,sqrt(err/4),maxerr,sqrt(err1000/4));
        }
        var names=new String[]{"static_guide","static_refit","mas_guide"};
        double[][] sets={{meta[4],meta[5],meta[6]},params,{-meta[7]*(1+meta[8])/2,-meta[7]*(1-meta[8])/2,meta[7]}};
        try(var o=out("bands","tensor,halfwidth_Hz,k,role,peak_Hz,comb_Hz,residual_Hz,integral,model_power,predicted,relative_error");
            var summary=out("summary","tensor,halfwidth_Hz,scale,total13,observed4,predicted4,observed_fraction,predicted_over_measured13,relative_sum_error,mape,max_abs_relative")){
            for(int m=0;m<sets.length;m++){
                double[] w=csa(sets[m],meta[0]/step,48);
                for(int j=0;j<widths.length;j++){
                    double[] y=areas[j];
                    double a=0,b=0,total=0,obs=0,pred=0,mape=0,maxRel=0;
                    for(int i=4;i<=8;i++){a+=y[i]*w[i];b+=w[i]*w[i];}
                    double scale=a/b;
                    for(int i=0;i<13;i++){
                        int k=i-6,h=abs(k);String role=h<=2?"fit":h<=4?"target":"other";
                        double p=scale*w[i],r=p/y[i]-1,calc=f+step*k;total+=y[i];
                        if(h==3||h==4){obs+=y[i];pred+=p;mape+=abs(r)/4;maxRel=max(maxRel,abs(r));}
                        o.printf(Locale.ROOT,"%s,%d,%d,%s,%.10f,%.10f,%.10f,%.12f,%.12f,%.12f,%.12f%n",names[m],widths[j],k,role,peaks[i],calc,peaks[i]-calc,y[i],w[i],p,r);
                    }
                    summary.printf(Locale.ROOT,"%s,%d,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f%n",
                        names[m],widths[j],scale,total,obs,pred,obs/total,pred/total,pred/obs-1,mape,maxRel);
                }
            }
        }
    }
    public static void main(String[] args)throws IOException{run();}
}
