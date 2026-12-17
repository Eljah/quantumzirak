package speed;

import java.util.*;
import static java.lang.StrictMath.*;
import static java.util.Locale.ROOT;

/** Design exercise. All angles except outputs are in radians. No experimental phase inputs. */
final class Separation {
    static final int[] F={480,720,960,1200,1440};
    static final int N=2048;
    static final double REF=480, B=50000, R=18000, GAMMA=7.0056;
    // Alternating gains in the rotating components change the modulus of B.
    static double[] response(double e) {
        double h=sqrt(B*B-R*R),c2=0,c4=0,c6=0;
        for(int k=0;k<N;k++){
            double u=2*PI*k/N,x=R*(1+e)*cos(u),y=R*(1-e)*sin(u);
            double dm=sqrt(x*x+y*y+h*h)-B;
            c2+=dm*cos(2*u);c4+=dm*cos(4*u);c6+=dm*cos(6*u);
        }
        return new double[]{2*c2/N,2*c4/N,2*c6/N};
    }
    static double[] weights(boolean trend) {
        double[] x=new double[F.length];double[][] rows=new double[F.length][];
        for(int i=0;i<F.length;i++){
            x[i]=REF/F[i];rows[i]=trend?new double[]{1,F[i]/REF,x[i]}:new double[]{1,x[i]};
        }
        double[] b=Neutrons.ls(rows).b();double norm=0;
        for(int i=0;i<F.length;i++){
            x[i]-=b[0]+(trend?b[1]*F[i]/REF:0);norm+=x[i]*x[i];
        }
        for(int i=0;i<F.length;i++)x[i]/=norm;
        return x;
    }
    // Two orientations. For complex phase coefficients P_c-iP_s, the
    // sky-fixed frequency response is -i*exp(i*m*angle)/(m*f).
    static double chord(double a,int m){return 2*abs(sin(m*a/2));}
    static double noise(double a,int m,double norm){
        return sqrt(2)*norm*m*REF/1000/chord(a,m);
    }
    static String num(double d){return Double.isFinite(d)&&abs(d)<1e10?String.format(ROOT,"%.9f",d):"";}
    static void tab(java.io.PrintWriter w,String key,double a,double norm) {
        double c=chord(a,3),d=chord(a,4),p=noise(a,3,norm),q=noise(a,4,norm);
        w.printf(ROOT,"%s,%.9f,%.10f,%.10f,%s,%s,%s%n",key,toDegrees(a),c,d,num(p),num(q),num(max(p,q)));
    }
    // Five hardware azimuths and five rates. u is phase in the hardware frame.
    // Held out: one complete azimuth. All numbers below are synthetic.
    static void five()throws Exception{
        try(var w=Neutrons.out("five_turns","m,case,omit_deg,sd_all_Hz,local_re,local_im,external_re,external_im,err_local_Hz,err_both_Hz")){
            double[] weights=weights(true);
            for(int m:new int[]{3,4})for(String kind:new String[]{"local","external","one_error","locked_error"}){
                double[] real=new double[5],imag=new double[5];
                for(int j=0;j<5;j++){
                    double a=j*2*PI/5,p=m*a;
                    double x=5+(kind.equals("one_error")&&j==2?.05:0);
                    double ext=switch(kind){case "local"->0;case "locked_error"->.05;default->1;};
                    for(int i=0;i<F.length;i++){
                        double z=F[i]/REF,scale=1000./(m*F[i]);
                        double re=scale*ext*sin(p)+3*j+(j-1)*z;
                        double im=-scale*(x+ext*cos(p))+7-j+(j+1)*z;
                        real[j]-=weights[i]*im*m*REF/1000;
                        imag[j]+=weights[i]*re*m*REF/1000;
                    }
                }
                for(int hold=0;hold<5;hold++){
                    double xr=0,xi=0,r=0,t=0;
                    for(int j=0;j<5;j++)if(j!=hold){
                        double p=m*j*2*PI/5;
                        xr+=real[j]/4;xi+=imag[j]/4;r+=cos(p)/4;t+=sin(p)/4;
                    }
                    double a=0,b=0,n=0;
                    for(int j=0;j<5;j++)if(j!=hold){
                        double p=m*j*2*PI/5,c=cos(p)-r,d=sin(p)-t;
                        a+=c*(real[j]-xr)+d*(imag[j]-xi);
                        b+=c*(imag[j]-xi)-d*(real[j]-xr);n+=c*c+d*d;
                    }
                    a/=n;b/=n;double l=xr-a*r+b*t,k=xi-b*r-a*t,p=m*hold*2*PI/5;
                    double e0=hypot(real[hold]-xr,imag[hold]-xi);
                    double e1=hypot(real[hold]-l-a*cos(p)+b*sin(p),imag[hold]-k-a*sin(p)-b*cos(p));
                    w.printf(ROOT,"%d,%s,%d,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f%n",m,kind,72*hold,
                        sqrt(Neutrons.dot(weights,weights)/5)*m*REF/1000,l,k,a,b,e0,e1);
                }
            }
        }
    }
    public static void run()throws Exception{
        five();
        try(var w=Neutrons.out("coil","epsilon,Hz,B2_nT,B4_nT,B6_nT,approx_B4_nT,nu4_Hz,phase4_mrad")){
            for(double e:new double[]{.001,.005,.01,.02,.05}){
                double[] v=response(e);
                double theory=-B*pow(R/B,4)*e*e/4;
                for(int f:F)w.printf(ROOT,"%.4f,%d,%.9f,%.10f,%.10f,%.10f,%.10f,%.10f%n",
                    e,f,v[0],v[1],v[2],theory,v[1]*GAMMA,v[1]*GAMMA*1000/(4*f));
            }
        }
        try(var w=Neutrons.out("speed_weights","background,f_Hz,c,norm");
            var g=Neutrons.out("angle","background,deg,chord3,chord4,sd3_Hz,sd4_Hz,worst_Hz");
            var ex=Neutrons.out("injection","background,m,angle_deg,external_Hz,coil_Hz,leakage_fraction,estimated_real_Hz,estimated_imag_Hz")){
            for(boolean tr:new boolean[]{false,true}){
                String key=tr?"linear":"constant";
                double[] c=weights(tr);double norm=sqrt(Neutrons.dot(c,c));
                for(int i=0;i<F.length;i++)w.printf(ROOT,"%s,%d,%.12f,%.10f%n",key,F[i],c[i],norm);
                for(int j=0;j<=360;j++)tab(g,key,toRadians(.5*j),norm);
                tab(g,key,2*PI/7,norm);
                // Two orientations, 1 Hz external component at phase zero,
                // 5 Hz local component. Detector offsets differ per angle.
                for(int m:new int[]{3,4})for(double a:new double[]{PI/4,2*PI/7,PI/6}){
                    for(double drift:new double[]{0,.01}){
                        double dx=0,dy=0;
                        for(int h=0;h<=1;h++)for(int i=0;i<F.length;i++){
                            double u=h*a*m,scale=1000./(m*F[i]);
                            double re=scale*sin(u)+2+3*h+(tr?(.7-.8*h)*F[i]/REF:0);
                            double im=-scale*(cos(u)+5*(1+h*drift))+6-h+(tr?(.3+.7*h)*F[i]/REF:0);
                            dx+=(2*h-1)*c[i]*re;dy+=(2*h-1)*c[i]*im;
                        }
                        double vr=sin(a*m),vi=1-cos(a*m),f=m*REF/1000/(vr*vr+vi*vi);
                        ex.printf(ROOT,"%s,%d,%.9f,1,5,%.3f,%.10f,%.10f%n",key,m,toDegrees(a),drift,(dx*vr+dy*vi)*f,(dy*vr-dx*vi)*f);
                    }
                }
            }
        }
    }
}
