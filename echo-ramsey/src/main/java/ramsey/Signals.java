package ramsey;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.StrictMath.*;
import static ramsey.Pulses.*;

/** Fourier test in the quasistatic limit: frequency shifts are constant during an interrogation. */
public final class Signals {
    static double[] response(Setting s, double angle) {
        return new Response(s).at(angle);
    }
    // First component = DC, remaining components are signed cos coefficients.
    static double[] wave(int channel,double amplitude,int points){
        double[] c=new double[4];
        for(int i=0;i<points;i++){
            double u=2*PI*i/points, v=amplitude*cos(u);
            Setting s=Pulses.main(K).vary(channel==1?v:0,channel==2?v:0);
            Matrix core=s.core();
            double y=s.value(core,90);
            c[0]+=y/points;
            c[1]+=2*y*cos(u)/points;
            c[2]+=2*y*cos(2*u)/points;
            c[3]+=2*s.value(core,35)*cos(u)/points;
        }
        return c;
    }
    static void invert() throws Exception {
        double[] r=response(Pulses.main(K),90);
        try(var out=new PrintWriter("results/signals.csv")){
            out.println("order,channel,observed,linear_rad_s,matched_rad_s,matched_over_2pi_mHz,dc,primary,harmonic2,angle35");
            for(int m:new int[]{2,3,4})for(int j=1;j<=2;j++){
                double a=observed(m),v=a/r[j],lin=v;
                for(int z=0;z<5;z++)v+=(a-wave(j,v,32)[1])/r[j];
                double[] y=wave(j,v,64);
                if(abs(y[1]-a)>2e-10)throw new AssertionError("fundamental");
                out.printf(Locale.ROOT,"%d,%s,%.12f,%.12f,%.12f,%.10f,%.12f,%.12f,%.12f,%.12f%n",
                    m,j==1?"kappa":"lambda",a,lin,v,1000*v/(2*PI),y[0],y[1],y[2],y[3]);
            }
        }
    }
    static void mix()throws Exception{
        // Assign both fitted lower *sidereal* harmonics to kappa, with their measured phases.
        double[][] b=new double[2][2];
        for(String row:Files.readAllLines(Path.of("data/ion_fit.csv"))){
            var t=row.split(",");
            if(!row.startsWith("main,sidereal,")||Integer.parseInt(t[2])>2)continue;
            b[Integer.parseInt(t[2])-1]=new double[]{Double.parseDouble(t[3]),Double.parseDouble(t[4])};
        }
        try(var out=new PrintWriter("results/mixing.csv")){
            out.println("kappa,component,order,cos_p,sin_p,amplitude_p,ratio_to_a4");
            for(double k:new double[]{.10,.13,.16}){
                double slope=response(Pulses.main(k),90)[1];
                for(int count:new int[]{1,2,3}){
                    double[] wave=new double[128];
                    for(int i=0;i<wave.length;i++){
                        double h=2*PI*i/wave.length,x=0;
                        for(int j=0;j<2;j++)if((count&(1<<j))!=0)
                            x+=(b[j][0]*cos((j+1)*h)+b[j][1]*sin((j+1)*h))/slope;
                        Setting s=Pulses.main(k+x);
                        wave[i]=s.value(s.core(),90);
                    }
                    for(int m=1;m<=4;m++){
                        double c=0,y=0;
                        for(int i=0;i<wave.length;i++){
                            double u=2*PI*m*i/wave.length;
                            c+=2*wave[i]*cos(u)/wave.length;y+=2*wave[i]*sin(u)/wave.length;
                        }
                        out.printf(Locale.ROOT,"%.2f,%s,%d,%.12f,%.12f,%.12f,%.10f%n",k,
                                count==3?"both":Integer.toString(count),m,c,y,hypot(c,y),hypot(c,y)/observed(4));
                    }
                }
            }
        }
    }
    // Contrast cancelling the local kappa and a common *relative* optical readout change.
    static void angles()throws Exception{
        try(var out=new PrintWriter("results/angles.csv")){
            out.println("kappa,angle,w0,w90,residual_slope,apparent4,noise_per_sqrt_cycle,cycles_for_3se,cycles_for_5se");
            for(double k:new double[]{-.03289,.10,.13,.16}){
                var r=new Response(Pulses.main(k));
                double[] a=r.at(0),b=r.at(90);
                for(int theta=5;theta<90;theta+=5){
                    double[] m=r.at(theta);
                    double den=a[0]*b[1]-a[1]*b[0];
                    double w0=(m[0]*b[1]-m[1]*b[0])/den,w90=(a[0]*m[1]-a[1]*m[0])/den;
                    double j=m[2]-w0*a[2]-w90*b[2];
                    double effect=observed(4)*j/b[2];
                    // Equally many trials per angle, well sampled and known phase.
                    double noise=sqrt(6*(m[0]*(1-m[0])+w0*w0*a[0]*(1-a[0])+w90*w90*b[0]*(1-b[0])));
                    out.printf(Locale.ROOT,"%.5f,%d,%.10f,%.10f,%.10f,%.10f,%.10f,%.0f,%.0f%n",
                        k,theta,w0,w90,j,effect,noise,ceil(9*pow(noise/effect,2)),ceil(25*pow(noise/effect,2)));
                }
            }
        }
    }
    static void run()throws Exception{invert();mix();angles();}
}
