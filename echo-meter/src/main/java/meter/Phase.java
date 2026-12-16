package meter;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;

/** Four phase settings for the spectator observable of release 13. */
public final class Phase {
    record Z(double re,double im){
        Z plus(Z b){return new Z(re+b.re,im+b.im);}
        Z times(Z b){return new Z(re*b.re-im*b.im,im*b.re+re*b.im);}
        double norm(){return re*re+im*im;}
    }
    static Z expi(double angle,double length){return new Z(length*cos(angle),length*sin(angle));}
    // Decomposition in echo-learn/checks/exact/generate.py, first qubit the most significant.
    static Z[][] gate(String[] r){
        double[] a=new double[6];for(int i=0;i<6;i++)a[i]=Double.parseDouble(r[i+2]);
        Z[][] u=new Z[4][4];
        for(int j=0;j<4;j++)for(int i=0;i<4;i++){
            double pre=((2*(j>>1)-1)*a[0]+(2*(j&1)-1)*a[1])/2;
            double post=((2*(i>>1)-1)*a[4]+(2*(i&1)-1)*a[5])/2;
            double b=a[2]-PI/4;
            if(Integer.bitCount(i)!=Integer.bitCount(j))u[i][j]=new Z(0,0);
            else if(j==0||j==3)u[i][j]=expi(pre+post-b,1.);
            else if(i==j)u[i][j]=expi(pre+post+b-PI/2,cos(2*a[3]));
            else u[i][j]=expi(pre+post+b,sin(2*a[3]));
        }
        return u;
    }
    static Z[] apply(Z[][] u,int shift,Z[] x){
        Z[] z=new Z[x.length];
        for(int i=0;i<z.length;i++){
            z[i]=new Z(0,0);
            for(int j=0;j<4;j++){
                int id=(i&~(3<<shift))|(j<<shift);
                z[i]=z[i].plus(u[(i>>shift)&3][j].times(x[id]));
            }
        }
        return z;
    }
    static int choose(int n,int r){
        if(r<0||r>n)return 0;
        int c=1;for(int i=1;i<=r;i++)c=c*(n+1-i)/i;
        return c;
    }

    static Map<Integer,Z[][]> gates=new HashMap<>();
    static double prob(int q,double delta) {
        double out=0;
        for(int r=0;r<=4;r++){
            double w=(double)choose(14,q-r)/choose(18,q);
            Z[] v=new Z[16];
            for(int i=0;i<16;i++)v[i]=new Z(Integer.bitCount(i)==r?1:0,0);
            v=apply(gates.get(14),0,apply(gates.get(12),2,v));
            for(int i=0;i<16;i++)v[i]=v[i].times(expi(((i&2)==0?-1:1)*delta/2,1));
            v=apply(gates.get(113),1,v);
            for(int i=0;i<16;i++)if((i&2)!=0)out+=w*v[i].norm();
        }
        return out;
    }
    static double[] binom(int n,double p){
        int m=(int)((n+1)*p);
        double[] a=new double[n+1];a[m]=1;
        for(int i=m;i>=1;i--)a[i-1]=a[i]*i/(n-i+1)*((1-p)/p);
        for(int i=m;i<n;i++)a[i+1]=a[i]*(n-i)/(i+1)*(p/(1-p));
        double sum=Arrays.stream(a).sum();
        for(int i=0;i<=n;i++)a[i]/=sum;
        return a;
    }
    static double reject(int n,int k,double x,double y){
        double[] a=binom(n,x),b=binom(n,y);
        for(int j=1;j<=n;j++)b[j]+=b[j-1];
        double prob=0;
        for(int j=0;j<=n;j++){
            if(j>=k)prob+=a[j]*b[j-k];
            if(j+k<=n)prob+=a[j]*(1-b[j+k-1]);
        }
        return max(0,min(1,prob));
    }
    static int cutoff(int n){
        double[] h=binom(2*n,.5);double p=0;
        for(int k=n;k>=0;k--){p+=2*h[n+k];if(p>.025)return k+1;}
        throw new IllegalStateException();
    }
    public static void run()throws IOException{
        for(String s:Files.readAllLines(Path.of("data/gates.csv")).subList(1,18)){
            var r=s.split(",");gates.put(100*Integer.parseInt(r[0])+Integer.parseInt(r[1]),gate(r));
        }
        try(var out=new PrintWriter("results/phase_scan.csv","UTF-8");
            var fit=new PrintWriter("results/phase_summary.csv","UTF-8");
            var power=new PrintWriter("results/phase_power.csv","UTF-8")){
            fit.println("Q,offset,cos,sin,contrast,shift_rad,p0,rotated_p0,rotated_p90");
            out.println("Q,phase_degrees,local,rotation,full,half");
            power.println("Q,total_shots,n,critical_difference,retained,null_size_max,power_min_grid,power_max_grid");
            for(int q:new int[]{9,10}){
                double a=(prob(q,0)+prob(q,PI))/2,b=prob(q,0)-a,c=prob(q,PI/2)-a;
                double amp=hypot(b,c);
                double delta=IEEEremainder(atan2(-b,c),PI);
                if(abs(prob(q,delta)-a)>1e-12)throw new IllegalArgumentException();
                fit.printf("%d,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f%n",q,a,b,c,2*amp,delta,a+b,prob(q,delta),prob(q,delta+PI/2));
                for(int j=0;j<=360;j+=5){
                    double u=Math.toRadians(j),p=prob(q,u);
                    if(abs(p-a-b*cos(u)-c*sin(u))>1e-12)throw new IllegalArgumentException();
                    out.printf("%d,%d,%.12f,%.12f,%.12f,%.12f%n",q,j,p,prob(q,u+delta),a,(p+a)/2);
                }
                for(int n:new int[]{250,500,1000,1500,3000,6000,12000}){
                    int k=cutoff(n);
                    double size=1-pow(1-reject(n,k,.5,.5),2);
                    for(double v:new double[]{.25,.50,.75,1}){
                        double low=1,high=0;
                        for(int deg=0;deg<=45;deg++){
                            double x=amp*v*cos(toRadians(deg)),y=amp*v*sin(toRadians(deg));
                            double pw=1-(1-reject(n,k,a+x,a-x))*(1-reject(n,k,a+y,a-y));
                            low=min(low,pw);high=max(high,pw);
                        }
                        power.printf("%d,%d,%d,%d,%.2f,%.10f,%.10f,%.10f%n",q,8*n,n,k,v,size,low,high);
                    }
                }
            }
        }
    }
    public static void main(String[] args)throws IOException{Locale.setDefault(Locale.ROOT);run();}
}

