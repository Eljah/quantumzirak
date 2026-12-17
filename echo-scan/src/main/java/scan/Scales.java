package scan;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Formatter;
import java.util.Locale;
import static java.lang.StrictMath.*;

/** Compare a single-level quadrupole shift with the coefficient of m^2.
 * All energies here are divided by hbar. Use the signed E-field gradient
 * of Dreissen et al. (2022), supplementary equations (8) and (9).
 */
public final class Scales {
    private static final double J=3.5, E=1.602176634e-19, H=6.62607015e-34;
    private static final double A0=5.29177210544e-11, M=171.93584*1.66053906892e-27;
    private static final double Q=-0.0297*E*A0*A0;
    private record Case(String source,double kHz,double betaDeg) {}
    private static final Case[] SETTINGS={
        new Case("dreissen_low",200,25),
        new Case("dreissen_high",290,25),
        new Case("dreissen_2022",266,25),
        new Case("yeh_fig7_a",237,26.8),
        new Case("yeh_fig7_b",202,26.8),
        new Case("yeh_fit",235.72,26.8),
        new Case("test_beta25_a",237,25),
        new Case("test_beta25_b",202,25),
        new Case("yeh_optical",211.97,26.8)
    };

    public static void run() throws Exception {
        Files.createDirectories(Path.of("results"));
        try (var scales=new Formatter(Files.newBufferedWriter(Path.of("results/scales.csv")), Locale.ROOT);
             var levels=new Formatter(Files.newBufferedWriter(Path.of("results/scales_levels.csv")),Locale.ROOT)) {
            scales.format("setting,axial_kHz,beta_deg,gradient_V_m2,kappa_m2_rad_s,omega_half_rad_s,nu_half_mHz,absolute_ratio,absolute_kappa_max_beta_rad_s,four_abs_kappa_rad_s,four_nu_half_mHz,theta_abs_from_123_level,theta_abs_from_123_m2\n");
            levels.format("setting,abs_m,omega_rad_s,delta_from_half_rad_s,fitted_kappa_from_gap_rad_s\n");
            for (Case c: SETTINGS) {
                double g=-M*pow(2*PI*c.kHz*1e3,2)/E;
                double pref=2*PI*Q*g/(4*H*J*(2*J-1));
                double u=pref*(3*pow(cos(toRadians(c.betaDeg)),2)-1);
                double k=-3*u, half=u*(J*(J+1)-3*0.25);
                String inferred=c.source.equals("yeh_fit")
                    ? String.format(Locale.ROOT,"%.9f,%.9f",0.0297*0.123/abs(half),0.0297*0.123/abs(k)) : ",";
                scales.format("%s,%.2f,%.1f,%.6f,%.12f,%.12f,%.9f,%.6f,%.12f,%.12f,%.9f,%s\n",
                    c.source,c.kHz,c.betaDeg,g,k,half,1000*half/(2*PI),abs(half/k),
                    6*abs(pref),4*abs(k),4000*half/(2*PI),inferred);
                double trace=0;
                for(double m=.5;m<=J;m+=1) {
                    double omega=u*(J*(J+1)-3*m*m), gap=omega-half;
                    if(abs(gap-k*(m*m-.25))>1e-14) throw new IllegalStateException("level gap");
                    trace+=2*omega;
                    levels.format("%s,%.1f,%.12f,%.12f,%s\n",c.source,m,omega,gap,
                            m==.5 ? "" : String.format(Locale.ROOT,"%.12f",gap/(m*m-.25)));
                }
                if(abs(trace)>1e-14 || abs(half+5*k)>1e-14) throw new IllegalStateException("tensor normalization");
            }
        }
    }
    public static void main(String[] args) throws Exception {run();}
}
