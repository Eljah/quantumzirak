package measure;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.StrictMath.*;
import static java.nio.charset.StandardCharsets.UTF_8;

/** One set of 2,373 Berkeley records, processed seven ways, descriptive only. */
public final class Fine {
    public static void main(String[] args) throws IOException {
        List<String> input=Files.readAllLines(Path.of("data/fine_profiles.csv"),UTF_8);
        int[] scales={1,2,4,5,10,20,40};
        if(input.size()!=1+scales.length)throw new IOException("Unexpected row count");
        Files.createDirectories(Path.of("results"));
        try(var out=new PrintWriter("results/fine_peaks.csv",UTF_8);
            var spec=new PrintWriter("results/fine_spectrum.csv",UTF_8)){
            out.println("step_ns,records,N,mean_IQ_variance,ratio_to_white,mean_increment_variance,lag1,peak_k,peak_MHz,peak_amplitude,k9_amplitude,k36_amplitude");
            spec.println("step_ns,harmonic,MHz,real,imag,amplitude");
            double base=0;
            for(int i=0;i<scales.length;i++){
                String[] v=input.get(i+1).split(",");
                int step=Integer.parseInt(v[0]);
                double left=Double.parseDouble(v[1]),right=Double.parseDouble(v[2]);
                double[] y=Arrays.stream(v[3].split(" ")).mapToDouble(Double::parseDouble).toArray();
                int n=y.length;
                if(step!=scales[i]||step*n!=3200||left<=0||right<=0)
                    throw new IOException("Invalid profile "+step);
                double avg=Arrays.stream(y).average().orElseThrow();
                double level=(left+right)/2;
                if(i==0)base=level;
                // Var(B-A) = Var(A) + Var(B) - 2 Cov(A,B), pooled over both quadratures.
                double rho=(left+right-avg)/(2*sqrt(left*right));
                double[] amp=new double[41];int peak=4;
                for(int k=4;k<=40;k++){
                    double re=0,im=0,scale=(2*k==n?1.0:2.0)/n;
                    for(int t=0;t<n;t++){
                        double a=2*PI*k*t/n, value=scale*(y[t]/avg-1);
                        re+=value*cos(a);
                        im-=value*sin(a);
                    }
                    amp[k]=hypot(re,im);
                    if(amp[k]>amp[peak])peak=k;
                    spec.printf(Locale.ROOT,"%d,%d,%.5f,%.11g,%.11g,%.11g\n",step,k,k/3.2,re,im,amp[k]);
                }
                out.printf(Locale.ROOT,"%d,2373,%d,%.10g,%.10g,%.10g,%.10g,%d,%.5f,%.11g,%.11g,%.11g\n",
                    step,n,level,level*step/base,avg,rho,peak,peak/3.2,amp[peak],amp[9],amp[36]);
            }
            if(out.checkError()||spec.checkError())throw new IOException("Could not write fine control");
        }
    }
}
