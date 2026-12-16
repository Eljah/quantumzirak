package learn;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;
import java.util.stream.Collectors;

/** Agrawal et al., Fig. 8. Values and gaps in percentage points. */
public final class Bench {
    private Bench() {}
    private static final int N = 10;
    private static final String[] METHODS = {"PostBQP", "RNN", "Transformer"};

    public static void main(String[] args) throws IOException {
        run();
    }

    private static List<String[]> rows(String name, int n) throws IOException {
        List<String[]> data = Files.readAllLines(Path.of("data/bench_" + name + ".csv"))
                .stream().skip(1).map(s -> s.split(",")).toList();
        if (data.size() != n) throw new IOException("Unexpected row count in " + name);
        return data;
    }

    private static void add(StringBuilder csv, Object... values) {
        csv.append(Arrays.stream(values).map(x -> x instanceof Double
                ? String.format(Locale.ROOT, "%.9f", x) : x.toString())
                .collect(Collectors.joining(","))).append('\n');
    }

    private static void save(String name, StringBuilder csv) throws IOException {
        Files.writeString(Path.of("results/bench_" + name + ".csv"), csv);
    }

    private static double sq(double x) { return x*x; }

    public static void run() throws IOException {
        List<String[]> fig8 = rows("fig8", 120);
        List<String[]> fig2 = rows("fig2", 16);
        List<String[]> models = rows("models", 6);
        StringBuilder points = new StringBuilder("edition,L,method,p,post_pct,net_pct,post_minus_net_pp,share_pct,single_bound_pp,omit_one_rmse_pp,post_halfbar_pp,net_halfbar_pp\n");
        StringBuilder summary = new StringBuilder("edition,L,method,rmse_pp,peak_p,first3_share_pct,first3_bound_pp,rest_bound_pp,bar_min_pp,bar_max_pp\n");
        StringBuilder grid = new StringBuilder("edition,L,hidden,S,fig2_rmse_pp,fig8_rnn_rmse_pp,difference_pp\n");
        StringBuilder limits = new StringBuilder("L,hidden,S,model,rmse_pp,single_max_pp,first3_rms_max_pp,first3_ratio_max\n");

        for (String version : List.of("arxiv", "prx")) for (int L : new int[]{10,18}) {
            double[][] acc = new double[3][N], bar = new double[3][N];
            for (String[] r : fig8) {
                if (!version.equals(r[0]) || L != Integer.parseInt(r[1])) continue;
                int k = Arrays.asList(METHODS).indexOf(r[2]);
                int i = (int)Math.round(10 * Double.parseDouble(r[3])) - 1;
                if (acc[k][i] != 0) throw new IOException("Duplicate point");
                double top = Double.parseDouble(r[9]);
                double scale = 40.0 / (Double.parseDouble(r[8]) - top);
                double value = 100 - (Double.parseDouble(r[5]) - top)*scale;
                if (!(value > 50 && value <= 100.001)) throw new IOException("Bad point");
                acc[k][i] = Math.min(100, value);
                bar[k][i] = (Double.parseDouble(r[7])-Double.parseDouble(r[6]))*scale/2;
            }
            for (int k = 1; k <= 2; k++) {
                double[] gap = new double[N];
                double total = 0, first3 = 0, min = 0, max = 0;
                int peak = 0;
                for (int i = 0; i < N; i++) {
                    if (acc[0][i] == 0 || acc[k][i] == 0) throw new IOException("Missing point");
                    gap[i] = acc[0][i] - acc[k][i];
                    if (Math.abs(gap[i]) > Math.abs(gap[peak])) peak = i;
                    total += sq(gap[i]);
                    if (i < 3) first3 += sq(gap[i]);
                    // Deliberately extreme sensitivity check within plotted bars.
                    double a = acc[0][i], b = acc[k][i], u = bar[0][i], v = bar[k][i];
                    min += sq(Math.max(0, Math.abs(gap[i])-u-v));
                    max += sq(Math.max(Math.min(100,a+u)-(b-v), Math.min(100,b+v)-(a-u)));
                }
                for (int i = 0; i < N; i++) {
                    add(points,version,L,METHODS[k],(i+1)/10.,acc[0][i],acc[k][i],gap[i],
                            100*sq(gap[i])/total,Math.abs(gap[i])/Math.sqrt(N),
                            Math.sqrt((total-sq(gap[i]))/(N-1)),bar[0][i],bar[k][i]);
                }
                double rmse = Math.sqrt(total/N);
                add(summary,version,L,METHODS[k],rmse,(peak+1)/10.,100*first3/total,
                        Math.sqrt(first3/N),Math.sqrt((total-first3)/N),Math.sqrt(min/N),Math.sqrt(max/N));
                if (k != 1) continue;
                for (String[] r : fig2) {
                    if (!version.equals(r[0]) || L != Integer.parseInt(r[1])) continue;
                    double y = Double.parseDouble(r[4]), low = Double.parseDouble(r[5]), high = Double.parseDouble(r[6]);
                    double value = Math.pow(10,(low-y)/(2*(low-high)));
                    add(grid,version,L,r[2],r[3],value,rmse,rmse-value);
                }
                if (L == 18 && version.equals("arxiv")) {
                    for (String[] r : models) {
                        double a = Double.parseDouble(r[4]), p = Double.parseDouble(r[5]), c = Double.parseDouble(r[6]);
                        double prediction = 100*Math.sqrt(c + a*Math.pow(320000./2500,-p));
                        limit(limits,r[1],"320000",r[2],prediction,first3);
                    }
                    limit(limits,"any","any","target",1,first3);
                }
            }
        }
        Files.createDirectories(Path.of("results"));
        save("points",points);
        save("summary",summary);
        save("grid",grid);
        save("limits",limits);
    }

    private static void limit(StringBuilder csv, String width, String budget, String model,
                              double threshold, double first3) {
        double normLimit = Math.sqrt(N)*threshold;
        add(csv,18,width,budget,model,threshold,normLimit,normLimit/Math.sqrt(3),normLimit/Math.sqrt(first3));
    }
}
