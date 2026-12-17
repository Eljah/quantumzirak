package turn;

import java.io.IOException;
import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Locale;
import static java.lang.Math.*;

/** Re-express published turntable data; no time-domain refit. */
public final class Quartz {
    private static double twoTails(double x) {
        // Gaussian integral expanded about 0. Only needed on [0,3].
        if (!(x >= 0 && x <= 3)) throw new IllegalArgumentException("out of range");
        double t=x,sum=t;
        for(int n=1; n<48; n++){
            t*=-x*x/(2*n);
            sum+=t/(2*n+1);
        }
        return 1-sqrt(2/PI)*sum;
    }
    private static double critical(){
        double lo=0,hi=3;
        for(int i=0;i<64;i++){
            double x=(lo+hi)/2;
            if(4*twoTails(x)>.05)lo=x; else hi=x;
        }
        return hi;
    }
    private static double d(String s){return Double.parseDouble(s);}
    private static PrintWriter output(String name,String header)throws IOException{
        var out=new PrintWriter(Files.newBufferedWriter(Path.of("results/quartz_"+name+".csv")));
        out.println(header);
        return out;
    }
    public static void run() throws IOException {
        Files.createDirectories(Path.of("results"));
        var perth=Files.readAllLines(Path.of("data/quartz_perth.csv")).subList(1,5);
        var tokyo=Files.readAllLines(Path.of("data/quartz_tokyo.csv")).subList(1,29);
        double z=critical();
        try(var tests=output("test","site,turn,sky,basis,z,p_two,p_family");
            var scale=output("perth","sky,part,critical,C_est_1e-18,C_se_1e-18,C_abs_max_1e-18,S_est_1e-18,S_se_1e-18,S_abs_max_1e-18");
            var limit=output("bounds","calibration,chi_deg,scale3,scale4,u3_max_1e-18,u4_max_1e-18,bound_111_1e-18,bound_110_1e-18,bound_100_1e-18,bound_all_1e-18")){
            for(String row : tokyo){
                String[] a=row.split(",");
                double score=d(a[4])/d(a[5]),p=twoTails(abs(score));
                tests.printf(Locale.ROOT,"Tokyo,%s,%s,%s%s,%.11f,%.11f,%.11f%n",a[0],a[1],a[2],a[3],score,p,min(1,p*28));
            }
            double chi=121.82,c=cos(toRadians(chi)),s=sin(toRadians(chi));
            double[] C={abs(s*c*c*c),abs(pow(c,4)-1)/8};
            double[] S={abs(s*(3*c*c-1)/2),abs(2*c*(c*c-1))/8};
            double[] wc=new double[2],ws=new double[2],u=new double[2];
            for(String row:perth){
                var a=row.split(",");
                int m=Integer.parseInt(a[0])-3;
                double x=d(a[2]),se=d(a[3]),fc=d(a[4])/10,fs=d(a[5])/10;
                double score=x/se,p=twoTails(abs(score)),r=abs(x)+z*se;
                tests.printf(Locale.ROOT,"Perth,2,%s,%s,%.11f,%.11f,%.11f%n",a[0],a[1],score,p,min(1,4*p));
                scale.printf(Locale.ROOT,"%s,%s,%.11f,%.11f,%.11f,%.11f,%.11f,%.11f,%.11f%n",a[0],a[1],z,x*fc,se*abs(fc),r*abs(fc),x*fs,se*abs(fs),r*abs(fs));
                wc[m]=abs(fc)/C[m];ws[m]=abs(fs)/S[m];u[m]=hypot(u[m],r);
            }
            // Reuse the same four constraints in every representation.
            for(String variant:new String[]{"C","S","large","rounded_large"}){
                double[] w=new double[2];
                for(int m=0;m<2;m++)w[m]=switch(variant){
                    case "C"->wc[m];
                    case "S"->ws[m];
                    case "large"->max(wc[m],ws[m]);
                    default->max(wc[m]+.005/C[m],ws[m]+.005/S[m]);
                };
                double a=w[0]*u[0], b=w[1]*u[1];
                double diagonal=a*sqrt(9./8),face=2*b/3,edge=b/2,all=hypot(diagonal,face);
                limit.printf(Locale.ROOT,"%s,%.3f,%.11f,%.11f,%.11f,%.11f,%.11f,%.11f,%.11f,%.11f%n",variant,chi,w[0],w[1],a,b,diagonal,face,edge,all);
            }
        }
    }
    public static void main(String[] args)throws IOException{run();}
}
