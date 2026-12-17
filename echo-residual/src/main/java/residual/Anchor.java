package residual;

import java.util.Locale;
import static java.lang.StrictMath.*;
import static residual.Fit.*;

/** Phase transfer from the 200 ns duration grid to its 100 ns midpoints. */
final class Anchor {
    // Keep the physical sine/cosine coefficients separate from the Rabi terms.
    static double[][] design(double rabi,int f,int offset,int sign){
        int d=f==0?6:8;
        double[][] z=new double[2*d][P];
        for(int j=0;j<P;j++){
            int k=(j/32)*d;
            double t=(40*(j%32)+offset)/1000., a=2*PI*rabi*t;
            z[k][j]=1; z[k+1][j]=cos(a); z[k+2][j]=sin(a);
            for(int i=0;i<3;i++)z[k+3+i][j]=(t-.62)*z[k+i][j];
            if(f!=0){
                z[k+6][j]=sign*cos(2*PI*f*t);
                z[k+7][j]=sign*sin(2*PI*f*t);
            }
        }
        return z;
    }
    // Form a small design matrix of cross products so that fit() returns
    // coefficients of the actual basis functions, before any phase shift.
    static double[] train(double[][] m,double[][] z){
        double[][] proj=new double[N][N],eye=new double[z.length][P];
        for(int i=0;i<z.length;i++){
            eye[i][i]=1;
            proj[i][64]=proj[64][i]=dot(z[i],m[64]);
            double[] tmp=new double[P];
            for(int j=0;j<P;j++)tmp[j]=dot(z[i],m[j]);
            for(int k=0;k<=i;k++)proj[i][k]=proj[k][i]=dot(z[k],tmp);
        }
        return fit(proj,eye,target(64));
    }
    static double[] residual(double[] v,double[][] z){
        double[] y=target(64);
        for(int i=0;i<z.length;i++)for(int j=0;j<P;j++)y[j]+=v[i]*z[i][j];
        return y;
    }
    static double se(double[] delta,int[] counts,double gain,int n){
        double q=0;
        for(int i=0;i<counts.length;i++)q+=pow(delta[i]-counts[i]*gain,2);
        return sqrt(q*counts.length/(counts.length-1))/n;
    }
    static void run() throws Exception {
        try(var w=Study.out("anchor","file,f_mhz,offset_ns,n,base_mse,end_mse,start_mse,end_gain,start_gain,end_se,start_se")){
            for(Mode m:data())if(!m.axes().get(0).odd().isEmpty()){
                for(int f:new int[]{5,10})for(int dt:m.file().equals("0.0103")?new int[]{20,0}:new int[]{0}){
                    double r=m.rabi(), b=0,e=0,s=0;
                    int n=0;
                    int[] counts=new int[15];
                    double[] de=new double[15],ds=new double[15];
                    for(Axis a:m.axes()){
                        double[] v=train(a.train().m(),design(r,0,0,1));
                        double[] u=train(a.train().m(),design(r,f,0,1));
                        double[] base=residual(v,design(r,0,dt,1));
                        double[] end=residual(u,design(r,f,dt,1));
                        double[] start=residual(u,design(r,f,dt,f==5?-1:1));
                        for(Block t:a.odd()){
                            if(t.time()%200!=100)throw new IllegalArgumentException("duration grid");
                            int i=(t.time()-2100)/200;
                            double lb=loss(t.m(),base),le=loss(t.m(),end),ls=loss(t.m(),start);
                            n+=t.n(); b+=lb; e+=le; s+=ls;
                            counts[i]+=t.n(); de[i]+=lb-le; ds[i]+=lb-ls;
                        }
                    }
                    w.printf(Locale.ROOT,"%s,%d,%d,%d,%.13f,%.13f,%.13f,%.13f,%.13f,%.13f,%.13f%n",
                            m.file(),f,dt,n,b/n,e/n,s/n,(b-e)/n,(b-s)/n,
                            se(de,counts,(b-e)/n,n),se(ds,counts,(b-s)/n,n));
                }
            }
        }
    }
}
