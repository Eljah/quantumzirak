package turn;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;

/** Counterexamples for flat and full-turn measurements. Uses results from Ion.run(). */
public final class Controls {
    static void ellipse()throws IOException{
        String[] header=Files.readAllLines(Path.of("results/ion_fit.csv")).get(0).split(",");
        String[] row=Files.readAllLines(Path.of("results/ion_fit.csv")).get(1).split(",");
        var fit=new HashMap<String,Double>();
        for(int i=1;i<header.length;i++)fit.put(header[i],Double.parseDouble(row[i]));
        double a=fit.get("offset_Hz"),b=fit.get("cos2_Hz"),c=fit.get("sin2_Hz");
        double d=fit.get("cos4_Hz"),e=fit.get("sin4_Hz");
        // q = (d-i e)/(b-i c). The complex field is exp(i t)-conj(q) exp(-i t).
        double u=(b*d+c*e)/(b*b+c*c),v=(c*d-b*e)/(b*b+c*c),r=hypot(u,v);
        double rss=0,maxDiff=0;
        try(var p=Cone.file("coil_scan","id,nominal_deg,changed_deg,field_ratio,measured_Hz,extended_Hz,quadratic_ellipse_Hz,curve_difference_Hz")){
            for(String s:Files.readAllLines(Path.of("results/ion_scan.csv")).stream().skip(1).toList()){
                String[] z=s.split(",");double t=toRadians(Double.parseDouble(z[1])),obs=Double.parseDouble(z[2]);
                double x=(1-u)*cos(t)+v*sin(t),y=v*cos(t)+(1+u)*sin(t);
                double beta=atan2(y,x),pred=a+(b*(cos(2*beta)+u)+c*(sin(2*beta)-v))/(1-r*r);
                double baseline=Double.parseDouble(z[4]),delta=pred-baseline;
                rss+=pow(pred-obs,2);maxDiff=max(maxDiff,abs(delta));
                p.printf("%s,%.10f,%.10f,%.12f,%.12f,%.12f,%.12f,%.12f%n",z[0],toDegrees(t),toDegrees(beta),hypot(x,y),obs,baseline,pred,delta);
            }
        }
        try(var p=Cone.file("coil_summary","q_re,q_im,ellipticity,max_deflection_deg,gain_ratio,amplitude6_Hz,tail_bound_Hz,max_diff_at_points_Hz,rss_ellipse_Hz2,rss_extended_Hz2")){
            double amp6=r*hypot(d,e);
            p.printf("%.14f,%.14f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f%n",
                    u,v,r,toDegrees(asin(r)),(1+r)/(1-r),amp6,amp6/(1-r),maxDiff,rss,fit.get("rss24_Hz2"));
        }
    }
    static void triad()throws IOException{
        try(var p=Cone.file("cone_triad","rotation_111_deg,cos_x,cos_y,cos_z,F_static,F_cone_magic,cone_minus_reference")){
            for(double angle:new double[]{0,20,acos(-7./20)*60/PI,40,60}){
                double t=toRadians(angle),c=cos(t),s=sin(t)/sqrt(3),m=(1-c)/3;
                double x=m+c,y=m+s,z=m-s;
                double f=pow(x,4)+pow(y,4)+pow(z,4)-.6;
                double avg=Cone.p4(Cone.MAGIC)*f;
                p.printf("%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f%n",angle,x,y,z,f,avg,avg-f);
            }
        }
    }
    public static void run()throws IOException{ellipse();triad();}
}
