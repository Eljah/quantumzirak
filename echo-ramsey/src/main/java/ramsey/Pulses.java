package ramsey;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.StrictMath.*;

/** Exact piecewise propagation in a rotating frame. J is in units of hbar, time in seconds. */
public final class Pulses {
    static final int N=8;
    static final double WIDTH=14.95e-6, WAIT=1e-4, K=.13, SCALE=.77;
    static final int[] PHI={0,4,2,4,0,0,4,2,4,0};
    static final double[] D={420,-780,-180,540,540,-180,-780,420};
    static final class Matrix {
        final double[][] x=new double[N][N], y=new double[N][N];
        static Matrix id(){
            Matrix a=new Matrix();
            for(int i=0;i<N;i++)a.x[i][i]=1;
            return a;
        }
        Matrix times(Matrix a){
            Matrix b=new Matrix();
            for(int i=0;i<N;i++) for(int k=0;k<N;k++){
                double p=x[i][k],q=y[i][k];
                for(int j=0;j<N;j++){
                    b.x[i][j]+=p*a.x[k][j]-q*a.y[k][j];
                    b.y[i][j]+=p*a.y[k][j]+q*a.x[k][j];
                }
            }
            return b;
        }
        void axpy(double t,Matrix a){
            for(int i=0;i<N;i++) for(int j=0;j<N;j++){
                x[i][j]+=t*a.x[i][j]; y[i][j]+=t*a.y[i][j];
            }
        }
        Matrix power(int n){
            Matrix r=id(),a=this;
            for(;n>0;n>>=1){
                if((n&1)==1)r=a.times(r);
                if(n>1)a=a.times(a);
            }
            return r;
        }
        Matrix phase(double phi){
            // exp(i phi Jz) U exp(-i phi Jz)
            Matrix b=new Matrix();
            for(int i=0;i<N;i++)for(int j=0;j<N;j++){
                double c=cos(phi*(i-j)),s=sin(phi*(i-j));
                b.x[i][j]=x[i][j]*c-y[i][j]*s; b.y[i][j]=x[i][j]*s+y[i][j]*c;
            }
            return b;
        }
        double unitError(){
            double e=0;
            for(int i=0;i<N;i++)for(int j=0;j<N;j++){
                double a=i==j?-1:0,b=0;
                for(int k=0;k<N;k++){
                    a+=x[k][i]*x[k][j]+y[k][i]*y[k][j];
                    b+=x[k][i]*y[k][j]-y[k][i]*x[k][j];
                }
                e=max(e,hypot(a,b));
            }
            return e;
        }
        double prob(int i){return x[i][i]*x[i][i]+y[i][i]*y[i][i];}
    }
    record Setting(double k,double l,double hz,double rfError,double width,int repeats) {
        Setting vary(double dk,double dl){return new Setting(k+dk,l+dl,hz,rfError,width,repeats);}
        double diagonal(int j){
            double m=j-3.5;
            return 2*PI*hz*m+k*m*m+l*D[j]/1320;
        }
        // -i times the integrated Hamiltonian at zero drive phase, scaling and squaring.
        Matrix pulse(double angle){
            if(angle==0)return Matrix.id();
            double duration=angle/PI*width;
            Matrix m=new Matrix();
            for(int j=0;j<N;j++){
                m.y[j][j]=-duration*diagonal(j)/16;
                if(j>0)m.y[j][j-1]=m.y[j-1][j]=-angle*(1+rfError)*sqrt(j*(8-j))/32;
            }
            Matrix u=Matrix.id(),p=u;
            double f=1;
            for(int r=1;r<=22;r++){p=m.times(p);f/=r;u.axpy(f,p);}
            for(int r=0;r<4;r++)u=u.times(u);
            return u;
        }
        Matrix core(){
            Matrix free=new Matrix();
            for(int i=0;i<N;i++){
                double a=WAIT*diagonal(i);
                free.x[i][i]=cos(a);free.y[i][i]=-sin(a);
            }
            Matrix m=free.times(pulse(PI)).times(free);
            Matrix[] step={m,m.phase(2*PI/5),m.phase(4*PI/5)};
            Matrix block=Matrix.id();
            for(int p:PHI)block=step[p/2].times(block);
            return block.power(repeats);
        }
        Matrix complete(Matrix inside,double angle){
            Matrix first=pulse(toRadians(angle));
            return first.phase(PI).times(inside).times(first);
        }
        double value(Matrix inside,double angle){
            Matrix m=complete(inside,angle);
            return SCALE*(m.prob(3)+m.prob(4))/2;
        }
    }
    static Setting main(double k){return new Setting(k,0,0,0,WIDTH,575);}
    static final double HK=2e-4, HL=1e-3;
    static final class Response {
        final Setting[] runs;
        final Matrix[] cores;
        Response(Setting s){
            runs=new Setting[]{s,s.vary(HK,0),s.vary(-HK,0),s.vary(2*HK,0),s.vary(-2*HK,0),
                s.vary(0,HL),s.vary(0,-HL),s.vary(0,2*HL),s.vary(0,-2*HL)};
            cores=new Matrix[runs.length];
            for(int i=0;i<runs.length;i++)cores[i]=runs[i].core();
        }
        double[] at(double angle){
            double[] p=new double[runs.length];
            for(int i=0;i<runs.length;i++)p[i]=runs[i].value(cores[i],angle);
            return new double[]{p[0],(8*(p[1]-p[2])-p[3]+p[4])/(12*HK),
                (8*(p[5]-p[6])-p[7]+p[8])/(12*HL)};
        }
    }
    static double observed(int order)throws IOException{
        for(String line:Files.readAllLines(Path.of("data/ion_fit.csv"))){
            if(line.startsWith("main,sidereal,"+order+","))return Double.parseDouble(line.split(",")[5]);
        }
        throw new IOException("missing fit");
    }
    static void run()throws Exception{
        double amp=observed(4);
        try(PrintWriter tab=new PrintWriter("results/pulse_response.csv");
            PrintWriter stress=new PrintWriter("results/pulse_stress.csv")){
            tab.println("width_us,kappa,angle_deg,p,dk,dl,rank2_pp,rank4_pp,efficiency_pp,unit_error");
            for(double width:new double[]{0,WIDTH,15e-6}) for(double k:new double[]{-.03289,.10,.13,.16}){
                Response r=new Response(new Setting(k,0,0,0,width,575));
                double[] ref=r.at(90);
                for(int a=0;a<=90;a+=5){
                    var p=r.at(a);
                    double err=r.runs[0].complete(r.cores[0],a).unitError();
                    if(err>1e-8)throw new AssertionError("unitarity "+err);
                    tab.printf(Locale.ROOT,"%.2f,%.5f,%d,%.11f,%.10f,%.10f,%.9f,%.9f,%.9f,%.3g%n",
                        width*1e6,k,a,p[0],p[1],p[2],100*amp*p[1]/ref[1],100*amp*p[2]/ref[2],100*amp*p[0]/ref[0],err);
                }
            }
            stress.println("hz,rf_error,angle_deg,p_minus,p_plus,p,dk,dl,unit_error");
            for(double hz:new double[]{-1600,-100,-10,0,10,100,1600})for(double eps:new double[]{-.02,-.005,0,.005,.02}){
                var r=new Response(new Setting(K,0,hz,eps,WIDTH,575));
                for(int a:new int[]{35,90}){
                    var p=r.at(a); Matrix u=r.runs[0].complete(r.cores[0],a);
                    stress.printf(Locale.ROOT,"%g,%.5f,%d,%.11f,%.11f,%.11f,%.10f,%.10f,%.3g%n",
                            hz,eps,a,SCALE*u.prob(3),SCALE*u.prob(4),p[0],p[1],p[2],u.unitError());
                }
            }
        }
    }
}
