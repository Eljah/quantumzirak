package axis;

import static java.lang.StrictMath.*;
import static java.util.Locale.ROOT;

/** Exploratory calculation for fixed readout time. Orthogonality between
 * shots reduces the 4-shot least-squares problem to 4 single-shot ones. */
final class Cone {
    static final int N=512;
    static double response(int cycles,int m,int component,double beat,double T2) {
        double f=240.0*cycles;
        int p=beat<0?6:8;
        double[][] b=new double[p+1][N];
        double[] y=new double[N];
        for(int i=0;i<N;i++) {
            double t=Frf.T*(i+.5)/N,u=2*PI*f*t/1000;
            double w=T2==0?1:exp(-t/T2);
            b[0][i]=w;b[1][i]=t*w;
            for(int h=1;h<=2;h++){b[2*h][i]=w*sin(h*u);b[2*h+1][i]=w*cos(h*u);}
            if(beat>=0) {
                double d=w*(beat==0?1:exp(-t/beat));
                b[6][i]=d*sin(2*PI*1.39*t);b[7][i]=d*cos(2*PI*1.39*t);
            }
            // Even and odd reversal channels. At matching parity remove
            // the instantaneous angle-dependent readout before scoring.
            b[p][i]=w*(component==0?cos(m*u):sin(m*u));
            y[i]=w*(component==0?sin(m*u):-cos(m*u))/(m*f);
        }
        return 1e6*sqrt(Frf.fit(b,y).rss()/N);
    }
    static double guarantee(double theta,double r3,double r4){
        double s=sin(theta),c=cos(theta);
        return min(sqrt(8./9)*s*s*s*c*r3,3.*s*s*s*s*r4/16);
    }
    static void run()throws Exception{
        try(var out=Frf.out("cone","cycles,f_Hz,T2_ms,beat_tau_ms,C3_urad_Hz,S3_urad_Hz,C4_urad_Hz,S4_urad_Hz,at21_urad_Hz,at_magic_urad_Hz,opt_deg,opt_urad_Hz")){
            for(double t2:new double[]{3,0})for(int h=1;h<=6;h++)for(double beat:new double[]{-1,0,.5,1,3}){
                double[] r=new double[4];
                for(int i=0;i<4;i++)r[i]=response(h,3+i/2,i%2,beat,t2);
                double a=min(r[0],r[1]),b=min(r[2],r[3]);
                double opt=max(PI/3,atan(16*sqrt(8./9)*a/(3*b)));
                out.printf(ROOT,"%d,%d,%.1f,%.1f",h,240*h,t2,beat);
                for(double x:r)out.print(","+Frf.fmt(x));
                out.printf(ROOT,",%.9f,%.9f,%.8f,%.9f%n",guarantee(toRadians(21),a,b),
                    guarantee(acos(1/sqrt(3)),a,b),toDegrees(opt),guarantee(opt,a,b));
            }
        }
        // Conventional oscillatory phase of the probe in Eq. 3. The sign
        // depends on the zero-crossing definition; give magnitudes.
        try(var tab=Frf.out("projection","tilt_deg,q,second_mrad,fourth_mrad,fourth_px")){
            for(double angle:new double[]{21,toDegrees(asin(.36)),toDegrees(acos(1/sqrt(3))),78.752}){
                double q=(1-cos(toRadians(angle)))/(1+cos(toRadians(angle)));
                tab.printf(ROOT,"%.8f,%.10f,%.9f,%.9f,%.9f%n",angle,q,q*1000,q*q*500,q*q*71.5/PI);
            }
        }
    }
}
