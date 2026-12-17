package sidere;

import java.io.*;
import java.util.Locale;
import static java.lang.Math.*;

/**
 * Synthetic setup with rotation about the Earth's axis. Amplitude refers
 * to phase inside a turn, multiplied by the total rate in Hz.
 */
public final class Polar {
    static final double A=sqrt(8./9)/3, B=1.5/32;
    static double[] gains(int delay,int order){
        double a=delay*PI*Bands.OFFSET;
        return new double[]{pow(2*abs(sin(3*a)),order),pow(2*abs(sin(4*a)),order)};
    }
    static double[] response(int delay,int order,double beta){
        double[] g=gains(delay,order);
        double s=sin(beta),c=cos(beta);
        return new double[]{2*g[1]*pow(s,4)/32,B*g[1]*pow(s,4),A*g[0]*pow(s,3)*c};
    }
    static void run()throws Exception{
        try(var out=new PrintWriter("results/polar.csv")){
            out.println("order,delay_d,theta_deg,axis100,axis110,axis111,min_gain,min_gain_over_noise");
            for(int order=0;order<=2;order++){
                for(int d=order==0?0:1;d<=(order==0?0:182);d++){
                    double[] g=gains(d,order);
                    double beta=max(PI/3,atan2(A*g[0],B*g[1]));
                    var r=response(d,order,beta);
                    double floor=min(r[1],r[2]);
                    out.printf(Locale.ROOT,"%d,%d,%.9f,%.11f,%.11f,%.11f,%.11f,%.11f%n",
                            order,d,toDegrees(beta),r[0],r[1],r[2],floor,floor/sqrt(order==0?1:order==1?2:6));
                }
            }
        }
    }
}
