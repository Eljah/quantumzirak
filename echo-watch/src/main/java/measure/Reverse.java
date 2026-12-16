package measure;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.Locale;

/** Postselected partial-measurement reversal. Two incompatible definitions of
 * fidelity are kept separate: root state fidelity (ion), and process overlap
 * (photon). No count-level likelihood is constructed from digitized markers.
 */
public final class Reverse {
    static final double BRANCH = 0.0355;
    static final Path DATA = Path.of("data");
    static final Path OUT = Path.of("results");

    static void check(boolean pass) {
        if (!pass) throw new IllegalArgumentException("Check reversal inputs or model");
    }
    static PrintWriter output(String suffix) throws IOException {
        return new PrintWriter(Files.newBufferedWriter(
            OUT.resolve("reverse_" + suffix + ".csv"), StandardCharsets.UTF_8));
    }
    static double single(double p, double x) {
        return (1 - x + x * Math.sqrt(1 - p)) / Math.sqrt(1 - p * x);
    }
    record Recovery(double success, double fidelity, double dephased) {}

    // Input is a pure qubit with population x of state 1.
    // Keep unnormalized blocks until BOTH no-leakage flags are known.
    static Recovery two(double p, double x, double branch) {
        double q = 1 - p, e = branch * p, a = 1 - x + e * x;
        double zero = q * a, one = q * x + e * a;
        double prob = zero + one;
        double overlapDiag = ((1 - x) * zero + x * one) / prob;
        double overlapCoherent = 2 * q * x * (1 - x) / prob;
        check(prob > 0 && prob <= 1 + 1e-12);
        return new Recovery(prob, Math.sqrt(overlapDiag + overlapCoherent),
                Math.sqrt(overlapDiag));
    }

    // Upper limit on the overlap of a baseline mixed state with an
    // equatorial pure target if diagonality of the output is imposed.
    static double compatibleBaseline(double rootFidelity) {
        check(rootFidelity > Math.sqrt(.5) && rootFidelity <= 1);
        return .5 + rootFidelity * Math.sqrt(1 - rootFidelity * rootFidelity);
    }
    static final class Group {
        final String label;
        int n, better, robust;
        double minF = 1, minGain = 1, maxBaseline, sqSingle, sqRecovery, sqDephased;
        Group(String label) { this.label = label; }
        void add(double f, double reference, double stress, Recovery predicted, double baseline) {
            n++;
            minF = Math.min(minF, f);
            minGain = Math.min(minGain, f - reference);
            maxBaseline = Math.max(maxBaseline, baseline);
            if (f > reference) better++;
            if (stress > 0) robust++;
            sqSingle += (f-reference)*(f-reference);
            sqRecovery += (f-predicted.fidelity)*(f-predicted.fidelity);
            sqDephased += (f-predicted.dephased)*(f-predicted.dephased);
        }
        void write(PrintWriter w) {
            check(n > 0);
            w.printf(Locale.ROOT, "%s,%d,%d,%d,%.8f,%.8f,%.8f,%.8f,%.8f,%s\n",
                    label,n,better,robust,minF,minGain,Math.sqrt(sqSingle/n),
                    Math.sqrt(sqRecovery/n),Math.sqrt(sqDephased/n),
                    maxBaseline > 0 ? String.format(Locale.ROOT, "%.8f", maxBaseline) : "");
        }
    }

    static void ion() throws IOException {
        var rows = Files.readAllLines(DATA.resolve("reverse_ion.csv"));
        check(rows.size() == 37 && rows.get(0).startsWith("state,index,p,"));
        Group all = new Group("all"), poles = new Group("poles");
        Group eq = new Group("equator"), strong = new Group("equator_p_ge_0.7");
        try (var w = output("ion"); var s = output("models")) {
            w.println("state,index,p,F_observed,F_single_ideal,F_recovery_model,F_full_dephasing_model," +
                    "success_equal_ideal,success_recovery_model,gain_over_single,stress_gain," +
                    "max_baseline_overlap_if_diagonal_stress");
            for (int i=1; i<rows.size(); i++) {
                var v = rows.get(i).split(",",-1);
                check(v.length == 8 && Integer.parseInt(v[1]) == 1 + (i-1)%9);
                double x = switch (v[0]) {
                    case "zero" -> 0;
                    case "one" -> 1;
                    case "plusX", "minusY" -> .5;
                    default -> throw new IllegalArgumentException(v[0]);
                };
                double p = Double.parseDouble(v[2]);
                double lo = Double.parseDouble(v[3]), hi = Double.parseDouble(v[4]);
                double f = 1 - Double.parseDouble(v[5]), fLo = 1 - Double.parseDouble(v[7]);
                check(0<lo && lo<p && p<hi && hi<1 && fLo<f && f<1);
                Recovery ideal = two(p,x,0), predicted = two(p,x,BRANCH);
                check(Math.abs(ideal.fidelity-1)<1e-12 && Math.abs(ideal.success-(1-p))<1e-12);
                double ref = single(p,x);
                // Deliberately adverse rounding and baseline offsets, not a confidence interval.
                double stressF = fLo - .01 - .02*(1-fLo);
                double stress = stressF - single(Math.max(0,lo-.001),x);
                double bound = x == .5 ? compatibleBaseline(stressF) : 0;
                all.add(f,ref,stress,predicted,0);
                if (x==.5) {
                    eq.add(f,ref,stress,predicted,bound);
                    if (p>=.7) strong.add(f,ref,stress,predicted,bound);
                } else poles.add(f,ref,stress,predicted,0);
                w.printf(Locale.ROOT,"%s,%s,%.6f,%.6f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%s\n",
                        v[0],v[1],p,f,ref,predicted.fidelity,predicted.dephased,ideal.success,
                        predicted.success,f-ref,stress,
                        bound>0 ? String.format(Locale.ROOT,"%.8f",bound) : "");
            }
            check(eq.n==18 && strong.n==6 && poles.n==18);
            s.println("subset,n,better_than_single,better_stress,min_F,min_gain," +
                    "rmse_single,rmse_recovery,rmse_full_dephasing,max_baseline_overlap_if_diagonal_stress");
            for (Group group : new Group[]{all,poles,eq,strong}) group.write(s);
            if (w.checkError() || s.checkError()) throw new IOException("Ion write failed");
        }
    }

    static double entropy(double p) {
        if (p==0 || p==1) return 0;
        return -(p*Math.log(p)+(1-p)*Math.log1p(-p))/Math.log(2);
    }
    static void photon() throws IOException {
        var rows = Files.readAllLines(DATA.resolve("reverse_photon.csv"));
        check(rows.size()==7 && rows.get(0).equals("index,p,process_fidelity"));
        try (var w=output("photon")) {
            w.println("index,p_plot,F_process,margin_above_EB,EB_weight_upper,EB_weight_upper_stress,"+
                    "success_ideal,I_first_flag_bits_ideal,I_both_pass_flag_bits_ideal");
            double last=0;
            for (int i=1;i<rows.size();i++) {
                var v=rows.get(i).split(",");
                double p=Double.parseDouble(v[1]), f=Double.parseDouble(v[2]);
                check(i==Integer.parseInt(v[0]) && p>last && p<1 && f>0.5 && f<=1);
                last=p;
                // Model for equiprobable basis labels. The theoretical success
                // probability is input independent after both complementary filters.
                double firstInfo=entropy(p/2)-entropy(p)/2;
                double q=1-p, bothInfo=entropy((q+q)/2)-.5*(entropy(q)+entropy(q));
                check(firstInfo>0 && bothInfo==0);
                w.printf(Locale.ROOT,"%d,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.8f,%.8f\n",
                        i,p,f,f-.5,2*(1-f),Math.min(1,2*(1-f+.003)),q,firstInfo,bothInfo);
            }
            check(Math.abs(last-.895)<.002);
            if (w.checkError()) throw new IOException("Photon write failed");
        }
    }
    public static void main(String[] args) throws IOException {
        Files.createDirectories(OUT);
        ion();
        photon();
    }
}
