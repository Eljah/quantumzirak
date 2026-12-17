package rotor;

import java.io.*;
import java.util.*;
import java.nio.file.*;
import static java.lang.Math.*;

/** Frequency-to-phase transfer in the idealized indirect dimension of Meriles et al. */
public final class Xenon {
    record Setup(double spin,int n,double dt,double width){}
    record Analysis(int nuisance,int rank,double minGain,double maxGain){}
    static final class Basis {
        final ArrayList<double[]> unit=new ArrayList<>();
        double dot(double[] u,double[] v){
            double ans=0;
            for(int j=0;j<u.length;j++)ans+=u[j]*v[j];
            return ans;
        }
        double[] projectOff(double[] q){
            double[] r=q.clone();
            for(int pass=0;pass<2;pass++)for(double[] a:unit){
                double d=dot(a,r);
                for(int i=0;i<r.length;i++)r[i]-=a[i]*d;
            }
            return r;
        }
        void include(double[] col){
            double[] v=projectOff(col);double len=sqrt(dot(v,v));
            if(len>1e-10){for(int j=0;j<v.length;j++)v[j]/=len;unit.add(v);}
        }
    }
    static double[] eigen(double[][] a){
        int n=a.length;
        for(int trial=0;trial<120;trial++){
            int p=0,q=1;
            for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(abs(a[i][j])>abs(a[p][q])){p=i;q=j;}
            if(abs(a[p][q])<1e-16)break;
            double x=a[p][p],y=a[q][q],z=a[p][q];
            double phi=atan2(2*z,y-x)*.5,c=cos(phi),s=sin(phi);
            a[p][p]=c*c*x-2*c*s*z+s*s*y;a[q][q]=s*s*x+2*c*s*z+c*c*y;
            a[p][q]=a[q][p]=0;
            for(int i=0;i<n;i++)if(i!=p&&i!=q){
                double u=a[i][p],v=a[i][q];
                a[i][p]=a[p][i]=c*u-s*v;a[i][q]=a[q][i]=s*u+c*v;
            }
        }
        double[] res=new double[n];
        for(int i=0;i<n;i++)res[i]=a[i][i];
        Arrays.sort(res);
        return res;
    }
    static Analysis fit(Setup x,int k,double width,boolean unknownEndBias,boolean paired){
        int N=x.n;
        double[][] design=new double[unknownEndBias?14:10][N];
        for(int j=0;j<N;j++){
            double dt=x.dt*(1+k/64.),t=j*dt,w=exp(-PI*width*t);
            if(paired){
                // Use differences between opposite rotations with identical terminal phase.
                double reverse=j*x.dt*(1-k/64.);
                w=2/hypot(exp(PI*width*t),exp(PI*width*reverse));
            }
            design[0][j]=w;
            design[1][j]=j*w/N;
            for(int m=1;m<=4;m++){
                double arg=2*PI*floorMod(k*j*m,32)/32;
                // Integrated phase from a scalar frequency oscillation, scaled by spin rate.
                design[2*m][j]=w*sin(arg)/m;
                design[2*m+1][j]=w*(1-cos(arg))/m;
                if(unknownEndBias&&m>2){
                    design[2*m+4][j]=w*cos(arg);
                    design[2*m+5][j]=w*sin(arg);
                }
            }
        }
        Basis b=new Basis();
        for(int i=0;i<design.length;i++)if(i<6||i>=10)b.include(design[i]);
        int nuisance=b.unit.size();
        double[][] target=new double[4][];
        for(int i=0;i<4;i++)target[i]=b.projectOff(design[i+6]);
        for(double[] v:target)b.include(v);
        int rank=b.unit.size()-nuisance;
        double[][] gram=new double[4][4];
        for(int i=0;i<4;i++)for(int j=0;j<4;j++)gram[i][j]=b.dot(target[i],target[j]);
        double[] lambdas=eigen(gram);
        return new Analysis(nuisance,rank,rank==4?sqrt(lambdas[0])/x.spin:0,rank==0?0:sqrt(lambdas[3])/x.spin);
    }
    static int gcd(int a,int b){return b==0?a:gcd(b,a%b);}
    public static void run()throws IOException{
        String[] q=Files.readAllLines(Path.of("data/xe_protocol.csv")).get(1).split(",");
        Setup x=new Setup(Double.parseDouble(q[0]),Integer.parseInt(q[1]),Double.parseDouble(q[2])*1e-6,Double.parseDouble(q[4]));
        if(x.n!=32||x.spin*x.dt!=2)throw new IllegalArgumentException("Expected 32 points and two turns per increment.");
        try(var d=new PrintWriter(Files.newBufferedWriter(Path.of("results/xe_reverse.csv")))){
            d.println("width_Hz,k,forward_us,reverse_us,phases,rank34,smin_rad_Hz,sd_Hz_per_mrad");
            for(double width:new double[]{0,30,x.width,90,120})for(int k=0;k<=8;k++){
                Analysis p=fit(x,k,width,false,true);
                d.printf(Locale.ROOT,"%.0f,%d,%.6f,%.6f,%d,%d,%.15g,%s%n",width,k,x.dt*1e6*(1+k/64.),x.dt*1e6*(1-k/64.),
                    32/gcd(32,k),p.rank,p.minGain,p.rank<4?"NA":String.format(Locale.ROOT,"%.10f",.001/p.minGain));
            }
        }
        try(var a=new PrintWriter(Files.newBufferedWriter(Path.of("results/xe_steps.csv")));
            var b=new PrintWriter(Files.newBufferedWriter(Path.of("results/xe_optima.csv")));
            var c=new PrintWriter(Files.newBufferedWriter(Path.of("results/xe_basis.csv")))){
            a.println("width_Hz,k,step_us,turns_per_step,phases,rank_nuisance,rank34,smin_rad_Hz,smax_rad_Hz,rank34_free_end");
            b.println("width_Hz,k,step_us,phases,smin_rad_Hz,sd_Hz_per_mrad");
            c.println("k,point,time_us,end_deg,cos3_rad_Hz,sin3_rad_Hz,cos4_rad_Hz,sin4_rad_Hz");
            for(double width:new double[]{0,30,x.width,90,120}){
                double best=-1;int selected=0;
                for(int k=-8;k<=8;k++){
                    Analysis h=fit(x,k,width,false,false),free=fit(x,k,width,true,false);
                    a.printf(Locale.ROOT,"%.0f,%d,%.6f,%.8f,%d,%d,%d,%.15g,%.15g,%d%n",width,k,x.dt*1e6*(1+k/64.),2+k/32.,
                        32/gcd(32,abs(k)),h.nuisance,h.rank,h.minGain,h.maxGain,free.rank);
                    if(h.minGain>best+1e-14){best=h.minGain;selected=k;}
                }
                b.printf(Locale.ROOT,"%.0f,%d,%.6f,%d,%.15g,%.10f%n",width,selected,x.dt*1e6*(1+selected/64.),
                     32/gcd(32,abs(selected)),best,.001/best);
                if(width==x.width)for(int k:new int[]{0,selected})for(int j=0;j<x.n;j++){
                    double phase=floorMod(k*j,32)*2*PI/32;
                    c.printf(Locale.ROOT,"%d,%d,%.6f,%.6f",k,j,j*x.dt*1e6*(1+k/64.),toDegrees(phase));
                    for(int m=3;m<=4;m++)c.printf(Locale.ROOT,",%.15g,%.15g",sin(m*phase)/(m*x.spin),(1-cos(m*phase))/(m*x.spin));
                    c.println();
                }
            }
        }
    }
    public static void main(String[] args)throws IOException{run();}
}
