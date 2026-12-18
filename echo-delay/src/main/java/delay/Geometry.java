package delay;

import java.util.Locale;

/** Coordinates in metres, from LALDetectors.h. Angles point along propagation. */
final class Geometry {
    static final int POINTS = 2048, TOTAL = 3*POINTS;
    static final double C = 299792458, FS = 1024;
    static final double[][] SITES = {
        {-2161414.92636,-3834695.17889,4600350.22664},
        {-74276.0447238,-5496283.71971,3224257.01744},
        {4546374.099,842989.697626,4378576.96241}
    };
    static final int[] FIRST={0,0,1}, LAST={1,2,2};
    static final double[] BETAS={.5,1,2};
    static double gmst(int gps) {
        double d=(gps-18)/86400.0-7300.5; // valid for O3a
        double t=d/36525;
        return Math.toRadians((280.46061837+360.98564736629*d+.000387933*t*t-t*t*t/38710000)%360);
    }
    record Wave(String frame,int index,double beta,double az,double dec) {
        static Wave grid(String frame,int key) {
            int i=key%POINTS;
            double ra=i*Math.PI*(3-Math.sqrt(5))%(2*Math.PI);
            return new Wave(frame,i,BETAS[key/POINTS],ra,Math.asin(1-2*(i+.5)/POINTS));
        }
        static Wave zero() {return new Wave("zero",-1,0,0,0);}
        String params() {
            return String.format(Locale.ROOT,"%s,%d,%.1f,%.9f,%.9f",frame,index,beta,
                    Math.toDegrees(az),Math.toDegrees(dec));
        }
        double[] samples(int t) {
            double[] lag=new double[3];
            if (beta==0) return lag;
            double a=az-(frame.equals("sky") ? gmst(t):0);
            double[] k={Math.cos(a)*Math.cos(dec),Math.sin(a)*Math.cos(dec),Math.sin(dec)};
            for(int p=0;p<3;p++) {
                for(int j=0;j<3;j++) lag[p]+=(SITES[LAST[p]][j]-SITES[FIRST[p]][j])*k[j];
                lag[p]*=FS/(beta*C);
            }
            if(Math.abs(lag[1]-lag[0]-lag[2])>1e-10) throw new AssertionError("triangle");
            return lag;
        }
    }
    static void check() {
        double[] s=new Wave("sky",-1,1,Math.toRadians(120),Math.toRadians(30)).samples(1238175872);
        double[] ref={1.2731851610,23.3874195106,22.1142343497};
        for(int i=0;i<3;i++) if(Math.abs(s[i]-ref[i])>1e-6) throw new AssertionError("LAL");
    }
}
