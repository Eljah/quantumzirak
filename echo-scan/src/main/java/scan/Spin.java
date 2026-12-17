package scan;

import static java.lang.StrictMath.*;

/** Propagation in the rotating frame, hbar=1, basis m=-J,...,J. */
final class Spin {
    static final class Mat {
        final int n;
        final double[][] r,i;
        Mat(int n){this.n=n;r=new double[n][n];i=new double[n][n];}
        static Mat id(int n){
            var a=new Mat(n);
            for(int j=0;j<n;j++)a.r[j][j]=1;
            return a;
        }
        Mat times(Mat b){
            var c=new Mat(n);
            for(int j=0;j<n;j++)for(int k=0;k<n;k++){
                double x=r[j][k],y=i[j][k];
                for(int v=0;v<n;v++){
                    c.r[j][v]+=x*b.r[k][v]-y*b.i[k][v];
                    c.i[j][v]+=x*b.i[k][v]+y*b.r[k][v];
                }
            }
            return c;
        }
        Mat phase(double f){
            var b=new Mat(n);
            for(int j=0;j<n;j++)for(int k=0;k<n;k++){
                double x=cos(f*(j-k)),y=sin(f*(j-k));
                b.r[j][k]=r[j][k]*x-i[j][k]*y;
                b.i[j][k]=r[j][k]*y+i[j][k]*x;
            }
            return b;
        }
        Mat power(int e){
            Mat a=this,b=id(n);
            while(e>0){
                if((e&1)==1)b=a.times(b);
                e>>=1;
                if(e>0)a=a.times(a);
            }
            return b;
        }
        double p(int j){return r[j][j]*r[j][j]+i[j][j]*i[j][j];}
    }
    final int n;
    final double width;
    final Mat free,pi;
    final double[] h;
    Spin(int n,double k,double l,double us){
        this.n=n;width=us*1e-6;h=new double[n];
        free=new Mat(n);
        double j=(n-1)*.5,L=j*(j+1);
        for(int v=0;v<n;v++){
            double m=v-j,q=m*m;
            double D=(35*q*q-(30*L-25)*q+3*L*L-6*L)/(n==8?1320:300);
            h[v]=k*q+l*D;
            double angle=h[v]*(n==8?100:150)*1e-6;
            free.r[v][v]=cos(angle);free.i[v][v]=sin(angle);
        }
        pi=pulse(PI);
    }
    // +i throughout as in Shaniv's Eq. (5). The measured population uses a squared modulus.
    Mat pulse(double a){
        Mat m=new Mat(n),u=Mat.id(n),term=u;
        for(int j=0;j<n;j++){
            m.i[j][j]=h[j]*width*a/PI/16;
            if(j>0)m.i[j][j-1]=m.i[j-1][j]=a*sqrt(j*(n-j))/32;
        }
        double q=1;
        for(int d=1;d<=20;d++){
            term=term.times(m);q/=d;
            for(int j=0;j<n;j++)for(int k=0;k<n;k++){
                u.r[j][k]+=q*term.r[j][k];u.i[j][k]+=q*term.i[j][k];
            }
        }
        for(int d=0;d<4;d++)u=u.times(u);
        return u;
    }
    Mat block(){
        Mat b=Mat.id(n),m=free.times(pi).times(free);
        if(n==6)return m.phase(PI/2).times(m.phase(-PI/2));
        for(int p:new int[]{0,4,2,4,0,0,4,2,4,0})b=m.phase(p*PI/5).times(b);
        return b;
    }
    static final class Y {
        final Mat R,L,B;
        Y(double k,double l,double us,double degrees){
            Spin s=new Spin(8,k,l,us);
            R=s.pulse(toRadians(degrees));L=R.phase(PI);B=s.block();
        }
        double at(int steps){
            var u=L.times(B.power(steps)).times(R);
            return .5*(u.p(3)+u.p(4));
        }
    }
}
