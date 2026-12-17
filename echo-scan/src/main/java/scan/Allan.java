package scan;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Formatter;
import java.util.Locale;
import static java.lang.StrictMath.*;

/** Phase-averaged Allan deviation and phase extrema in an ideal 8 h record.
 * This is a conditional comparison across settings. There is no simultaneous
 * tracking record of the oscillation frequency of the ion in the trap.
 */
public final class Allan {
    private static final double PERIOD=86164.0905/4, DURATION=8*3600, K0=.13;
    private static void write(Formatter f,String model,double amplitude,String[] r) {
        int tau=Integer.parseInt(r[0]);
        double measured=Double.parseDouble(r[1]), top=Double.parseDouble(r[3]);
        double w=2*PI/PERIOD, x=w*tau/2;
        double prediction=amplitude*sin(x)*sin(x)/x;
        double length=DURATION-2*tau;
        double s=abs(sin(w*length)/(w*length));
        int n=(int)(DURATION/tau)-1;
        double b=abs(sin(n*w*tau)/(n*sin(w*tau)));
        double cmin=prediction*sqrt(1-s), dmin=prediction*sqrt(1-b);
        if(n<1 || !(top>=measured && measured>0 && prediction>0)) throw new IllegalArgumentException();
        f.format("%s,%d,%.12f,%.12e,%.12e,%.12e,%d,%.12e,%.12e,%.7f,%.7f,%.12e\n",
            model,tau,amplitude,prediction,cmin,prediction*sqrt(1+s),n,dmin,prediction*sqrt(1+b),
            prediction/measured,min(cmin,dmin)/top,amplitude*top/min(cmin,dmin));
    }
    public static void run() throws Exception {
        Files.createDirectories(Path.of("results"));
        String[] r4=Files.readAllLines(Path.of("data/signals.csv")).stream()
            .filter(row->row.startsWith("4,kappa,")).findFirst().orElseThrow().split(",");
        double linear=Double.parseDouble(r4[2])/(4.4*2*K0);
        double matched=abs(Double.parseDouble(r4[4]))/(2*K0);
        var data=Files.readAllLines(Path.of("data/allan.csv"));
        if(data.size()!=11) throw new IllegalArgumentException("expected 10 markers");
        try (var f=new Formatter(Files.newBufferedWriter(Path.of("results/allan_probe.csv")),Locale.ROOT)) {
            f.format("model,tau_s,required_fractional_amplitude,phase_rms,continuous_min,continuous_max,n_differences,blocks_min,blocks_max,rms_over_marker,min_over_top,amplitude_equivalent_to_top\n");
            for(int i=1;i<data.size();i++) {
                var r=data.get(i).split(",");
                if(Integer.parseInt(r[0])!=1<<(i-1)) throw new IllegalArgumentException("unexpected tau");
                write(f,"slope",linear,r);
                write(f,"matched",matched,r);
            }
        }
    }
    public static void main(String[] args) throws Exception {run();}
}
