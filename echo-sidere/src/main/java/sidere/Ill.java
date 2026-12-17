package sidere;

import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import static java.lang.StrictMath.*;

/** Neutron-to-Hg frequency ratio on a folded 24 h axis, Altarev et al., Fig. 1. */
final class Ill {
    private Ill() {}
    record Point(int field, double h, double drawn, double y, double err, boolean clipped) {}
    record Amp(double cosine, double sine) {
        Amp combine(Amp b,int sign){
            return new Amp((cosine+sign*b.cosine)/2,(sine+sign*b.sine)/2);
        }
    }

    // Floating intercept absorbs the published mean subtraction for each field.
    private static Amp fit(List<Point> pts, String variant, int field, int m){
        double sw=0, sc=0, ss=0, sy=0, cc=0, cs=0, st=0, cy=0, ty=0;
        for (Point p:pts) if(p.field==field && (!p.clipped || !variant.equals("drop_clipped"))) {
            double t=2*PI*m*(variant.equals("drawn") ? p.drawn : p.h)/24;
            double c=cos(t),s=sin(t),w=variant.equals("equal") ? 1 : 1/(p.err*p.err);
            sw+=w; sc+=w*c; ss+=w*s; sy+=w*p.y;
            cc+=w*c*c; cs+=w*c*s; st+=w*s*s; cy+=w*c*p.y; ty+=w*s*p.y;
        }
        cc-=sc*sc/sw; cs-=sc*ss/sw; st-=ss*ss/sw; cy-=sc*sy/sw; ty-=ss*sy/sw;
        double det=cc*st-cs*cs;
        return new Amp((st*cy-cs*ty)/det,(cc*ty-cs*cy)/det);
    }

    private static double sinc(double x){ return x==0 ? 1 : sin(x)/x; }
    // Average of cos(a*u)*cos(b*u) minus means, or sin(a*u)*sin(b*u), -1 <= u <= 1.
    private static double cov(double a,double b,int parity) {
        return (sinc(a-b)+parity*sinc(a+b))/2 - (parity==1?sinc(a)*sinc(b):0);
    }
    private static double fraction(double a,double b,int parity) {
        double h=cov(a,b,parity);
        return sqrt(max(0,1-h*h/(cov(a,a,parity)*cov(b,b,parity))));
    }
    static void run() throws Exception {
        List<Point> pts=new ArrayList<>();
        for(String row:Files.readAllLines(Path.of("data/spin_ill.csv"))) if(!row.startsWith("electric_sign,")){
            String[] v=row.split(",");
            pts.add(new Point(Integer.parseInt(v[0]),Double.parseDouble(v[1]),Double.parseDouble(v[3]),
                    Double.parseDouble(v[4]),Double.parseDouble(v[5]),v[6].equals("1")));
        }
        if(pts.size()!=63) throw new IllegalArgumentException("Expected 63 plotted bins");
        try(PrintWriter out=new PrintWriter("results/spin_ill.csv");
            PrintWriter geo=new PrintWriter("results/spin_window.csv")) {
            out.println("variant,harmonic,channel,cos_ppm,sin_ppm,amplitude_ppm");
            geo.println("duration_days,harmonic,phase_slip_degrees,fraction_min,fraction_max,max_noise_factor");
            for(int m=1;m<=4;m++){
                for (String v:List.of("bars","equal","drop_clipped","drawn")){
                    Amp plus=fit(pts,v,1,m),minus=fit(pts,v,-1,m),zero=fit(pts,v,0,m);
                    Amp[] a={plus,minus,zero,plus.combine(minus,1),plus.combine(minus,-1)};
                    String[] labels={"plus","minus","zero","even","odd"};
                    for (int j=0;j<a.length;j++) {
                        Amp u=a[j];
                        out.printf(Locale.ROOT,"%s,%d,%s,%.9f,%.9f,%.9f%n",v,m,labels[j],u.cosine,u.sine,hypot(u.cosine,u.sine));
                    }
                }
                double days=5.6,a=PI*m*days,b=a*(1+1/365.2422);
                double u=fraction(a,b,1),v=fraction(a,b,-1);
                geo.printf(Locale.ROOT,"%.1f,%d,%.9f,%.9f,%.9f,%.9f%n",days,m,360*m*days/365.2422,
                        min(u,v),max(u,v),1/min(u,v));
            }
        }
    }
}
