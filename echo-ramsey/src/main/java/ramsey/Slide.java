package ramsey;

import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;

/** Slide 34 in the Dreissen MITP talk. All calculations assume ideal instantaneous pulses. */
public final class Slide {
    private record Point(int id, double t, double y) {}
    private record Fit(double k, double scale, double mse) {}
    private static final int[] NUM = {9, 15, 5, 35};

    private static double probability(double phase) {
        double a = 0, b = 0;
        for (int j = 0; j < 4; j++) {
            // Subtract the common phase associated with m^2 = 1/4.
            double angle = j * (j + 1) * phase;
            a += NUM[j] * StrictMath.cos(angle);
            b += NUM[j] * StrictMath.sin(angle);
        }
        return (a * a + b * b) / 4096;
    }

    private static Fit fit(List<Point> data, double k, boolean fixed) {
        double xy = 0, xx = 0;
        for (Point p : data) {
            double v = probability(k * p.t);
            xy += v * p.y;
            xx += v * v;
        }
        double scale = fixed ? 0.75 : Math.min(1.0, Math.max(0.0, xy / xx));
        double ss = 0;
        for (Point p : data) {
            double diff = p.y - scale * probability(k * p.t);
            ss += diff * diff;
        }
        return new Fit(k, scale, ss / data.size());
    }

    private static Fit minimum(List<Point> data, boolean fixed) {
        double step = .0001;
        Fit best = fit(data, 0, fixed);
        for (int i = 1; i <= 2500; i++) {
            Fit candidate = fit(data, step * i, fixed);
            if (candidate.mse < best.mse) best = candidate;
        }
        double a = Math.max(0, best.k - step), b = Math.min(.25, best.k + step);
        for (int i = 0; i < 55; i++) {
            double l = (2*a+b)/3, r = (a+2*b)/3;
            if (fit(data,l,fixed).mse < fit(data,r,fixed).mse) b = r;
            else a = l;
        }
        return fit(data, (a+b)/2, fixed);
    }

    public static void run() throws Exception {
        // Check the weighted variance of m^2 using the small-phase limit.
        double z = 1e-4;
        if (Math.abs((1-probability(z))/(z*z) - 26.25) > 1e-5 ||
                probability(0) != 1 || probability(.3) != probability(-.3))
            throw new ArithmeticException("Spin-7/2 limit");
        var lines = Files.readAllLines(Path.of("data/slide.csv"));
        try (PrintWriter out = new PrintWriter(Files.newBufferedWriter(Path.of("results/slide_fit.csv")));
             PrintWriter point = new PrintWriter(Files.newBufferedWriter(Path.of("results/slide_points.csv")))) {
            out.println("part,threshold,omit,n,scale_model,k_model,abs_k_rad_s,scale,rmse");
            point.println("id,time_s,retrieval,k_model,prediction,residual");
            for (int cut : new int[]{150,120,180,0}) {
                String part = cut == 0 ? "line" : "marker";
                var all = new ArrayList<Point>();
                for (int i=1; i<lines.size(); i++) {
                    String[] a = lines.get(i).split(",");
                    if (a[0].equals(part) && Integer.parseInt(a[1]) == cut)
                        all.add(new Point(Integer.parseInt(a[2]), Double.parseDouble(a[5]), Double.parseDouble(a[6])));
                }
                if (all.size() != (cut == 0 ? 402 : 5)) throw new IllegalArgumentException("slide points");
                for (int omit = 0; omit <= (cut == 150 ? 5 : 0); omit++) {
                    var data = new ArrayList<>(all);
                    if (omit != 0) data.remove(omit-1);
                    for (boolean fixed : new boolean[]{false,true}) {
                        for (String tag : new String[]{"free","article","formula"}) {
                            Fit f = tag.equals("free") ? minimum(data,fixed)
                                    : fit(data, tag.equals("article") ? .13 : .03289, fixed);
                            out.printf(Locale.ROOT,"%s,%d,%d,%d,%s,%s,%.9f,%.9f,%.9f%n",
                                    part,cut,omit,data.size(),fixed?"0.75":"free",tag,f.k,f.scale,Math.sqrt(f.mse));
                            if (cut == 150 && omit == 0 && !fixed) for (Point p : data) {
                                double predicted = f.scale * probability(p.t * f.k);
                                point.printf(Locale.ROOT,"%d,%.9f,%.9f,%s,%.9f,%.9f%n",
                                        p.id,p.t,p.y,tag,predicted,p.y-predicted);
                            }
                        }
                    }
                }
            }
        }
    }
    public static void main(String[] args) throws Exception { run(); }
}
