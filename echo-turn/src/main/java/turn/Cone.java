package turn;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;

/** Unit fourth-order response along a cone. Analysis of published full-turn shifts is separate. */
public final class Cone {
    static final double MAGIC=acos(1/sqrt(3)), OPT=atan(sqrt(2048./81)), N=16;
    static final double CRIT=9.487729036781154; // chi-square(4) 0.95
    static double sinc(double a){return a==0?1:sin(a)/a;}
    record Geometry(double g100,double g110,double g111) {
        double floorGain(){return min(g110,g111);}
    }
    static Geometry geometry(double t,double exposure){
        double x=pow(sin(t),3)*cos(t)*sinc(3*PI*exposure/N);
        double y=pow(sin(t),4)/8*sinc(4*PI*exposure/N);
        return new Geometry(2*y,1.5*y,sqrt(8./9)*x);
    }
    static double p2(double t){return (3*pow(cos(t),2)-1)/2;}
    static double p4(double t){return (35*pow(cos(t),4)-30*pow(cos(t),2)+3)/8;}
    // Tail of chi-square_4(lambda) via Poisson mixture of even central chi-squares.
    static double power(double lambda){
        double z=CRIT/2,w=exp(-lambda/2),a=exp(-z),term=a*z,s=a+term,total=w*s;
        for(int j=1;j<=150;j++){
            term*=z/(j+1);s+=term;w*=lambda/(2*j);total+=w*s;
        }
        return total;
    }
    static double lambda80(){
        double a=0,b=80;
        for(int i=0;i<80;i++){
            double c=(a+b)/2;
            if(power(c)<.8)a=c;else b=c;
        }
        return (a+b)/2;
    }
    static PrintWriter file(String key,String header)throws IOException{
        var p=new PrintWriter(Files.newBufferedWriter(Path.of("results/"+key+".csv")));
        p.println(header);return p;
    }
    static void sweep(String label,double t,PrintWriter p){
        Geometry g=geometry(t,0);
        p.printf("%s,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f%n",
            label,toDegrees(t),p2(t),p4(t),g.g100,g.g110,g.g111,g.floorGain(),geometry(t,1).floorGain());
    }
    public static void run()throws IOException{
        try(var p=file("cone_gain","case,theta_deg,p2,p4,g100,g110,g111,gmin,gmin_box16")){
            for(int t=0;t<=90;t++)sweep("integer",toRadians(t),p);
            sweep("magic",MAGIC,p);sweep("optimum",OPT,p);
        }
        double boxOpt=atan(tan(OPT)*sinc(3*PI/N)/sinc(4*PI/N));
        try(var p=file("cone_power","case,theta_deg,bin_fraction,p2,gmin,lambda80,abs_g80_per_sigma")){
            for(double exposure:new double[]{0,1}){
                for(String label:List.of("magic","optimum","box_optimum")){
                    double t=switch(label){case "magic"->MAGIC;case "optimum"->OPT;default->boxOpt;};
                    double gain=geometry(t,exposure).floorGain();
                    p.printf("%s,%.12f,%.0f,%.12f,%.12f,%.12f,%.12f%n",label,toDegrees(t),exposure,p2(t),gain,
                            lambda80(),sqrt(2*lambda80()/N)/gain);
                }
            }
        }
        // Positive nonuniform azimuth weights. A full turn measured once per profile.
        try(var p=file("cone_profiles","m,component,sign,bin,azimuth_deg,relative_weight,weight")){
            for(int m:new int[]{3,4})for(String f:List.of("cos","sin"))for(int sign:new int[]{-1,1}){
                for(int i=0;i<N;i++){
                    double phi=i*2*PI/N;
                    double w=1+sign*.8*(f.equals("cos")?cos(m*phi):sin(m*phi));
                    p.printf("%d,%s,%d,%d,%.1f,%.12f,%.12f%n",m,f,sign,i,toDegrees(phi),w,w/N);
                }
            }
        }
        try(var p=file("lange_check","axis,raw_Hz,model_Hz,residual_Hz,sigma_if_independent_Hz,z_model,compensated_Hz,stat_error_Hz,z_stat,ratio_comp_to_78_7")){
            for(String row:Files.readAllLines(Path.of("data/lange_table.csv")).subList(1,4)){
                String[] s=row.split(",");
                double[] a=Arrays.stream(s).skip(1).mapToDouble(Double::parseDouble).toArray();
                double e=hypot(a[1],a[3]);
                p.printf("%s,%.4f,%.4f,%.4f,%.10f,%.10f,%.4f,%.4f,%.10f,%.10f%n",
                    s[0],a[0],a[2],a[0]-a[2],e,(a[0]-a[2])/e,a[4],a[5],a[4]/a[5],a[4]/78.7);
            }
        }
    }
    public static void main(String[] args)throws IOException{Locale.setDefault(Locale.ROOT);run();}
}
