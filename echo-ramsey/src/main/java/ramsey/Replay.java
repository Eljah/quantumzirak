package ramsey;
import java.util.*;
import java.nio.file.*;
import java.io.*;
import static java.lang.StrictMath.*;

/** Forward prediction. The coefficients and angles are frozen before accessing the test epochs. */
public final class Replay {
    static double cubic(double[] a,double phase) {
        double x=sin(Sky.CHI)*cos(phase+a[2]),y=sin(Sky.CHI)*sin(phase+a[2]),z=cos(Sky.CHI);
        double u=cos(a[1])*x+sin(a[1])*z,v=cos(a[1])*z-sin(a[1])*x;
        double p=cos(a[0])*u-sin(a[0])*y,q=sin(a[0])*u+cos(a[0])*y;
        return p*p*p*p+q*q*q*q+v*v*v*v-.6;
    }
    static final int ORDER=24;
    static double[] spectrum(double[] a,double scale,int angle,int bins){
        double[] b=new double[2*ORDER+1];
        for(int i=0;i<bins;i++){
            double phi=Sky.TWOPI*i/bins;
            var s=Pulses.main(Pulses.K).vary(0,scale*cubic(a,phi));
            double p=s.value(s.core(),angle);
            b[0]+=p/bins;
            for(int j=1;j<=ORDER;j++){
                b[2*j-1]+=2*p*cos(j*phi)/bins;b[2*j]+=2*p*sin(j*phi)/bins;
            }
        }
        return b;
    }
    static double pred(double[] b,double t){
        double p=b[0],phi=t*Sky.TWOPI/Sky.STAR;
        for(int j=1;j<=ORDER;j++)p+=b[2*j-1]*cos(j*phi)+b[2*j]*sin(j*phi);
        return p;
    }
    static void run()throws Exception{
        var rows=Files.readAllLines(Path.of("data/ion_runs.csv"));
        var fit=Files.readAllLines(Path.of("results/sky_fit.csv"));
        var r=new Pulses.Response(Pulses.main(Pulses.K));
        try(var out=new PrintWriter("results/replay.csv")){
            out.println("train,test,scale_per_F_rad_s,rmse_bg,rmse_linear,rmse_spin,weighted_nonlin_rms,a4_90,a4_35,phase_diff_deg,max_coef_change");
            for(String line:fit.subList(1,fit.size())){
                String[] c=line.split(",");
                double[] a=new double[]{Double.parseDouble(c[8]),Double.parseDouble(c[9]),Double.parseDouble(c[10])};
                double amp=Double.parseDouble(c[11]),g=amp/r.at(90)[2];
                var b=spectrum(a,g,90,128);var h=spectrum(a,g,35,128);var check=spectrum(a,g,90,256);
                double largest=0;
                for(int j=0;j<b.length;j++)largest=max(largest,abs(b[j]-check[j]));
                if(largest>2e-9)throw new AssertionError("Fourier grid");
                var u=new ArrayList<Sky.Row>();var v=new ArrayList<Sky.Row>();
                for(String x:rows.subList(1,rows.size())){
                    var f=x.split(",");
                    int n=Integer.parseInt(f[2]);long t=Long.parseLong(f[0])-Sky.START;
                    if(n==0||c[1].equals("early")&&t>=Sky.CUT||c[1].equals("late")&&t<Sky.CUT)continue;
                    double y=Double.parseDouble(f[1])/n;
                    double p=pred(b,t),lin=amp*cubic(a,t*Sky.TWOPI/Sky.STAR);
                    u.add(new Sky.Row(t,n,y-p));v.add(new Sky.Row(t,n,p-lin));
                }
                var prediction=new Sky.Sample("spin",u);var delta=new Sky.Sample("diff",v);
                double phase=toDegrees(acos(max(-1,min(1,(b[7]*h[7]+b[8]*h[8])/(hypot(b[7],b[8])*hypot(h[7],h[8]))))));
                out.printf(Locale.ROOT,"%s,%s,%.12f,%s,%s,%.12f,%.12f,%.12f,%.12f,%.7f,%.4g%n",c[0],c[1],g,c[17],c[18],
                    sqrt(prediction.rss/prediction.counts),sqrt(delta.rss/delta.counts),hypot(b[7],b[8]),hypot(h[7],h[8]),phase,largest);
            }
        }
    }
}
