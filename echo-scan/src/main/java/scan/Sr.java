package scan;

import java.io.*;
import java.util.*;
import static java.lang.StrictMath.*;
import static scan.Study.*;

/** Sr+ echoes with excitable j=5/2, m=-3/2. No fitted reference from panel 2c. */
final class Sr {
    static final int R=55,C=25;
    static final double[][][] Y=new double[2][R][C];
    static final double[] start={68,6,.015,.9,.015,26,5,0};
    static final double[] step={1e-4,2e-5,1e-6,1e-6,1e-6,.0001,1e-5,.0001};
    static final double[] cr=new double[C],si=new double[C];
    // Calculate the 25 phases by rephasing the final pulse, eliminating an overall phase.
    static double[][] model(double[] x,double us){
        Spin s=new Spin(6,x[0],x[7],us);
        var r=s.pulse(PI/2);var u=r;var b=s.block();
        double[][] z=new double[R][C];
        double[] a=new double[6],d=new double[6];
        for(int i=0;i<R;i++){
            u=b.times(u);
            for(int j=0;j<6;j++){
                a[j]=u.r[j][1]*r.r[1][j]-u.i[j][1]*r.i[1][j];
                d[j]=u.r[j][1]*r.i[1][j]+u.i[j][1]*r.r[1][j];
            }
            double t=(i+1)*.0006,shift=x[1]*t+x[2],g=cos(shift),h=sin(shift);
            double dc=x[4]+x[6]*t,gain=x[3]*exp(-x[5]*t);
            for(int j=0;j<C;j++){
                double co=g*cr[j]-h*si[j],sn=h*cr[j]+g*si[j];
                double re=a[5],im=d[5];
                for(int l=4;l>=0;l--){
                    double rr=co*re-sn*im+a[l];im=sn*re+co*im+d[l];re=rr;
                }
                z[i][j]=dc+gain*(re*re+im*im);
            }
        }
        return z;
    }
    static boolean use(String group,int ion,int i){
        return switch(group){
            case "all"->true;
            case "1","2"->ion==Integer.parseInt(group)-1;
            case "odd"->i%2==0;
            case "even"->i%2==1;
            case "early"->i<28;
            case "late"->i>=28;
            default->throw new IllegalArgumentException(group);
        };
    }
    static double rmse(double[][] z,String g,boolean train){
        int n=0;double q=0;
        for(int v=0;v<2;v++)for(int i=0;i<R;i++)if(use(g,v,i)==train){
            for(int j=0;j<C;j++){q+=sq(z[i][j]-Y[v][i][j]);n++;}
        }
        return n==0?Double.NaN:sqrt(q/n);
    }
    static double[] solve(double[][] a,double[] b,double mu){
        int n=b.length;
        double[][] m=new double[n][n+1];
        for(int i=0;i<n;i++){
            System.arraycopy(a[i],0,m[i],0,n);m[i][n]=b[i];m[i][i]*=1+mu;
        }
        for(int i=0;i<n;i++){
            int p=i;
            for(int k=i+1;k<n;k++)if(abs(m[k][i])>abs(m[p][i]))p=k;
            double[] t=m[p];m[p]=m[i];m[i]=t;
            double v=m[i][i];
            if(abs(v)<1e-16)throw new IllegalStateException("singular normal matrix");
            for(int j=i;j<=n;j++)m[i][j]/=v;
            for(int k=0;k<n;k++)if(k!=i){
                double u=m[k][i];
                for(int j=i;j<=n;j++)m[k][j]-=m[i][j]*u;
            }
        }
        double[] x=new double[n];
        for(int i=0;i<n;i++)x[i]=m[i][n];
        return x;
    }
    static double[] fit(double us,String g,int n){
        double[] x=start.clone();
        double mu=.001;
        for(int it=0;it<60;it++){
            var z=model(x,us);
            double current=rmse(z,g,true);
            double[][][] jaco=new double[n][R][C];
            for(int k=0;k<n;k++){
                double[] xx=x.clone();xx[k]+=step[k];var hi=model(xx,us);
                xx[k]=x[k]-step[k];var lo=model(xx,us);
                for(int i=0;i<R;i++)for(int j=0;j<C;j++)jaco[k][i][j]=(hi[i][j]-lo[i][j])/(2*step[k]);
            }
            var a=new double[n][n];var b=new double[n];
            for(int v=0;v<2;v++)for(int i=0;i<R;i++)if(use(g,v,i))
                for(int j=0;j<C;j++)for(int k=0;k<n;k++){
                    double d=jaco[k][i][j];
                    b[k]+=d*(Y[v][i][j]-z[i][j]);
                    for(int l=0;l<n;l++)a[k][l]+=d*jaco[l][i][j];
                }
            boolean improved=false;
            while(mu<1e9){
                var dx=solve(a,b,mu);
                var xx=x.clone();
                for(int i=0;i<n;i++)xx[i]+=dx[i];
                double next=rmse(model(xx,us),g,true);
                if(next<current){
                    x=xx;mu=max(mu*.2,1e-11);improved=true;
                    if(current-next<1e-14)return x;
                    break;
                }
                mu*=10;
            }
            if(!improved)return x;
        }
        throw new IllegalStateException("nonconvergence "+g);
    }
    static void run()throws Exception{
        for(int j=0;j<C;j++){cr[j]=cos(PI*j/12);si[j]=sin(PI*j/12);}
        var table=rows("sr_map");
        if(table.size()!=R*C*2)throw new AssertionError();
        int k=0;
        for(var r:table){
            int v=(int)val(r,0)-1,i=(int)val(r,1)-1,j=(int)val(r,2);
            if(k++!=C*(v*R+i)+j||val(r,3)!=(i+1)*600||val(r,4)!=j*15)throw new AssertionError("Sr grid");
            Y[v][i][j]=val(r,6);
        }
        try(var w=out("sr_fit","pulse_us,sample,model,k,b,f,a,dc,h,j,lambda,rmse,test_rmse");
            var h=out("sr_bins","pulse_us,sample,partition,cells,mse_gain,radius,min_gain,max_gain");
            var p=out("sr_replay","row,col,t_us,phi_deg,ion1,ion2,base,rank4")){
            for(double us:new double[]{0,8.99,10.5})for(String g:new String[]{"all","1","2","odd","even","early","late"}){
                double[][] base=null;
                for(int n:new int[]{7,8}){
                    double[] x=fit(us,g,n);var z=model(x,us);
                    w.printf("%.2f,%s,%s",us,g,n==7?"base":"rank4");
                    for(double v:x)w.printf(",%.10f",v);
                    w.printf(",%.12f,",rmse(z,g,true));
                    if(!g.equals("all"))w.printf("%.12f",rmse(z,g,false));
                    w.println();
                    if(n==7)base=z;
                    else{
                        boolean isTrain=g.equals("all");
                        int count=0;double gain=0,radius=0;
                        for(int v=0;v<2;v++)for(int i=0;i<R;i++)if(use(g,v,i)==isTrain){
                            for(int j=0;j<C;j++){
                                double y=Y[v][i][j];
                                gain+=sq(base[i][j]-y)-sq(z[i][j]-y);
                                radius+=abs(z[i][j]-base[i][j])/64;count++;
                            }
                        }
                        gain/=count;radius/=count;
                        h.printf("%.2f,%s,%s,%d,%.12f,%.12f,%.12f,%.12f%n",us,g,isTrain?"train":"test",count,gain,radius,gain-radius,gain+radius);
                    }
                    if(g.equals("all")&&us==8.99&&n==8){
                        for(int i=0;i<R;i++)for(int j=0;j<C;j++)
                            p.printf("%d,%d,%d,%d,%.7f,%.7f,%.10f,%.10f%n",i+1,j,600*(i+1),15*j,Y[0][i][j],Y[1][i][j],base[i][j],z[i][j]);
                    }
                }
            }
        }
    }
}
