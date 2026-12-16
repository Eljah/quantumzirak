package sync;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;

/** Paired settings, including every recorded outcome. All input counts are long. */
public final class Tables {
    private static final int TESTS = 7;
    private static final long[] TOTALS = {
        3_843_698_536L, 3_502_784_150L, 9_994_696_192L, 27_885L, 27_683L
    };
    private static final String[] KEYS = {
        "Vienna,6", "Vienna,7", "Vienna,8", "Munich,psi_plus", "Munich,psi_minus"
    };

    private record Run(String site, String label, long n, double a0, double b0, double phi) {
        static Run read(String line, int index) {
            String[] f = line.split(",", -1);
            if (f.length != 6 || !(f[0]+","+f[1]).equals(KEYS[index])) {
                throw new IllegalArgumentException("Invalid stratum " + line);
            }
            long a = Long.parseLong(f[2]), b = Long.parseLong(f[3]);
            long c = Long.parseLong(f[4]), d = Long.parseLong(f[5]);
            long n = Math.addExact(Math.addExact(a,b), Math.addExact(c,d));
            if (n != TOTALS[index] || Math.min(Math.min(a,b),Math.min(c,d)) <= 0) {
                throw new IllegalArgumentException("Invalid counts " + line);
            }
            // Products are in double to avoid overflow of the four-factor denominator.
            double phi = ((double)a*d - (double)b*c)
                       / Math.sqrt((double)(a+b)*(c+d)*(a+c)*(b+d));
            return new Run(f[0], f[1], n, (a+b)/(double)n, (a+c)/(double)n, phi);
        }
    }

    /** Two-sided standard normal tail by Simpson quadrature. */
    static double p(double z) {
        double x = Math.abs(z);
        if (x >= 10) {
            double term = 1, series = 1;
            for (int i=1; i<=14; i++) {term *= -(2*i-1)/(x*x); series += term;}
            return Math.sqrt(2/Math.PI)*Math.exp(-x*x/2)*series/x;
        }
        int steps = 8192;
        double h = (12 - x)/steps;
        double sum = Math.exp(-x*x/2) + Math.exp(-72);
        for (int i = 1; i < steps; i++) {
            double t = x + i*h;
            sum += (i%2 == 0 ? 2 : 4)*Math.exp(-t*t/2);
        }
        return Math.min(1, Math.sqrt(2/Math.PI)*sum*h/3);
    }
    static double critical(double alpha) {
        double lo = 0, hi = 12;
        for (int i = 0; i < 55; i++) {
            double mid = (lo+hi)/2;
            if (p(mid) > alpha) lo = mid;
            else hi = mid;
        }
        return (lo+hi)/2;
    }

    private static void output(StringBuilder out, List<Run> runs, double one, double family) {
        long n = 0, weight = 0;
        double score = 0;
        for (Run r : runs) {
            n += r.n;
            weight += r.n - 1; // null Var(phi | margins) = 1/(N-1)
            score += (r.n-1)*r.phi;
        }
        Run r = runs.get(0);
        double phi = score/weight, se = 1/Math.sqrt(weight), z = phi/se, pv = p(z);
        boolean single = runs.size()==1;
        String marginals = single
                ? String.format(Locale.ROOT, "%.12f,%.12f", r.a0, r.b0) : ",";
        out.append(String.format(Locale.ROOT,
            "%s,%s,%d,%s,%.12g,%.12g,%.9f,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g\n",
            r.site, single ? r.label : "fixed", n, marginals, phi, se, z, pv,
            Math.min(1, TESTS*pv), phi-one*se, phi+one*se, phi-family*se, phi+family*se));
    }

    public static void main(String[] args) throws IOException {
        List<String> lines = Files.readAllLines(Path.of("data/aggregate.csv"));
        if (lines.size()!=6 || !lines.get(0).equals("site,stratum,n00,n01,n10,n11")) {
            throw new IllegalArgumentException("Expected five 2x2 tables");
        }
        List<Run> runs = new ArrayList<>();
        for (int i = 0; i < KEYS.length; i++) runs.add(Run.read(lines.get(i+1),i));
        double one = critical(.05), family = critical(.05/TESTS);
        StringBuilder out = new StringBuilder(
            "site,stratum,N,p_A0,p_B0,phi,se_null,z,p_two,p_bonf7,lo95,hi95,lo95_bonf7,hi95_bonf7\n");
        for (Run run : runs) output(out, List.of(run), one, family);
        output(out,runs.subList(0,3),one,family);
        output(out,runs.subList(3,5),one,family);
        Files.createDirectories(Path.of("results"));
        Files.writeString(Path.of("results/tables.csv"),out,StandardCharsets.UTF_8);
    }
}
