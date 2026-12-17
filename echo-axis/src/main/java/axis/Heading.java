package axis;

import java.io.BufferedWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.LinkedHashMap;
import java.util.Locale;
import java.util.Map;

import static java.lang.StrictMath.*;

/** Kiehl et al. (2024). All series use a common 14-angle grid from Fig. 3(b). */
public final class Heading {
    private static final int N = 14;
    private record Sample(double[] angle, double[] y, double[] halfBar) {
        Sample() { this(new double[N], new double[N], new double[N]); }
    }
    private record Fit(double[] beta, double[] pred, double cv, double gain,
                       double largestLeaveOutChange, double residualNoise) {}
    private record Model(String tag, int[] cols) {}
    // 0 = intercept, 2k-1 = cos(k beta), 2k = sin(k beta)
    private static final Model[] MODELS = {
        new Model("cos1", new int[]{0,1}),
        new Model("cos1_and_h2", new int[]{0,1,3,4}),
        new Model("h1_h2", new int[]{0,1,2,3,4}),
        new Model("h1_h2_h3", new int[]{0,1,2,3,4,5,6})
    };
    private static double[] difference(double[] x, double[] y) {
        double[] diff = new double[N];
        for (int i=0; i<N; i++) diff[i] = x[i] - y[i];
        return diff;
    }
    private static double dot(double[] x, double[] y) {
        double s = 0;
        for (int i=0; i<N; i++) s += x[i] * y[i];
        return s;
    }
    private static double term(int col, double theta) {
        return col == 0 ? 1.0 : (col % 2 == 0 ? sin((col/2) * theta) : cos(((col+1)/2) * theta));
    }
    private static Fit fit(double[] angle, double[] y, int[] cols, boolean add4, double[] bars) {
        int p = cols.length + (add4 ? 2 : 0);
        double[][] q = new double[p][N], r = new double[p][p];
        double[] w = new double[N];
        for (int i=0; i<N; i++) w[i] = bars == null ? 1.0 : 1.0 / bars[i];
        for (int j=0; j<p; j++) {
            int col = j < cols.length ? cols[j] : 7+j-cols.length;
            for (int i=0; i<N; i++) q[j][i] = w[i] * term(col,toRadians(angle[i]));
            // Reorthogonalize before computing R^{-1} Q^T.
            for (int pass=0; pass<2; pass++) for (int k=0; k<j; k++) {
                double d = dot(q[j], q[k]);
                r[k][j] += d;
                for (int i=0; i<N; i++) q[j][i] -= d*q[k][i];
            }
            r[j][j] = sqrt(dot(q[j],q[j]));
            if (r[j][j]<1e-10) throw new IllegalStateException("rank deficiency");
            for (int i=0; i<N; i++) q[j][i] /= r[j][j];
        }
        double[][] map = new double[p][N];
        double[] b = new double[p];
        for (int j=p-1; j>=0; j--) {
            for (int i=0; i<N; i++) {
                double z = q[j][i] * w[i];
                for (int k=j+1; k<p; k++) z -= r[j][k]*map[k][i];
                map[j][i] = z / r[j][j];
            }
            b[j] = dot(map[j], y);
        }
        double[] c = map[p-2], s = map[p-1], pred = new double[N];
        double cc = dot(c,c), ss = dot(s,s), cs = dot(c,s);
        double gain = sqrt((cc+ss+hypot(cc-ss,2*cs))/2);
        double err = 0, worst = 0, rss = 0;
        for (int i=0; i<N; i++) {
            double h = 0, fitted = 0;
            for (int j=0; j<p; j++) {
                int col = j < cols.length ? cols[j] : 7+j-cols.length;
                fitted += b[j] * term(col,toRadians(angle[i]));
                h += q[j][i] * q[j][i];
            }
            if (1-h<=1e-10) throw new IllegalStateException("saturated leave-one-out");
            double d = y[i]-fitted;
            rss += d*d;
            double deleted = d/(1-h);
            pred[i] = y[i]-deleted;
            err += deleted*deleted;
            worst = max(worst, abs(deleted)*hypot(c[i],s[i]));
        }
        return new Fit(b,pred,sqrt(err/N),gain,worst,sqrt(rss/(N-p)));
    }

    private static String row(String format, Object... values) {
        return String.format(Locale.ROOT,format,values)+"\n";
    }
    public static void run() throws Exception {
        Map<String,Sample> raw = new LinkedHashMap<>();
        var lines = Files.readAllLines(Path.of("data/head_vectors.csv"));
        if (lines.size()!=1+13*N) throw new IllegalArgumentException("unexpected input length");
        for (int j=1; j<lines.size(); j++) {
            String[] f = lines.get(j).split(",",-1);
            Sample sample = raw.computeIfAbsent(f[0], key -> new Sample());
            int i = (j-1)%N;
            sample.angle[i] = Double.parseDouble(f[1]);
            sample.y[i] = Double.parseDouble(f[2]);
            sample.halfBar[i] = f[3].isEmpty() ? Double.NaN : Double.parseDouble(f[3]);
        }
        double[] angle = raw.get("Ramsey").angle, ramsey = raw.get("Ramsey").y, mean = new double[N];
        Map<String,double[]> series = new LinkedHashMap<>();
        for (var e:raw.entrySet()) {
            String id=e.getKey();
            Sample sample=e.getValue();
            series.put(id,sample.y);
            for (int i=0; i<N; i++) {
                if (abs(sample.angle[i]-angle[i])>.007) throw new IllegalArgumentException("angle mismatch");
                if (id.matches("Rabi_[ac][123]")) mean[i] += sample.y[i]/6;
            }
        }
        series.put("Rabi_mean",mean);
        series.put("Ramsey_residual_minus_Rabi_residual",difference(ramsey,mean));
        // MPE contrast removes any offset common to the three microwave settings.
        for (String panel : new String[]{"a","c"}) for (int k=1; k<=3; k++) {
            String id="Rabi_"+panel;
            double[] contrast = raw.get(id+k).y.clone();
            for (int j=1; j<=3; j++) if (j!=k)
                for (int i=0; i<N; i++) contrast[i] -= .5*raw.get(id+j).y[i];
            series.put("contrast_"+panel+k,contrast);
        }
        Files.createDirectories(Path.of("results"));
        try (BufferedWriter stats=Files.newBufferedWriter(Path.of("results/head_fits.csv"));
             BufferedWriter trace=Files.newBufferedWriter(Path.of("results/head_predictions.csv"))) {
            stats.write("series,background,weights,c4_nT,s4_nT,amp4_nT,cv0_nT,cv4_nT,worst_loo_vector_change_nT,gain,s_resid_nT\n");
            trace.write("series,beta_deg,y_nT,heldout_cos1_nT,heldout_cos1_and_h4_nT\n");
            for (var e:series.entrySet()) {
                String name=e.getKey();
                double[] y=e.getValue();
                for (Model model:MODELS) {
                    boolean sensitivity = model==MODELS[0] && (name.equals("Ramsey") || name.matches("Rabi_[ac][123]"));
                    for (int weighted=0; weighted <= (sensitivity?1:0); weighted++) {
                        double[] bars=weighted==0?null:raw.get(name).halfBar;
                        Fit base=fit(angle,y,model.cols,false,bars), full=fit(angle,y,model.cols,true,bars);
                        int k=model.cols.length;
                        double c=full.beta[k],s=full.beta[k+1];
                        stats.write(row("%s,%s,%s,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f",name,model.tag,
                                weighted==0?"unit":"inverse_bar_squared",c,s,hypot(c,s),base.cv,full.cv,
                                full.largestLeaveOutChange,full.gain,full.residualNoise));
                        if (model==MODELS[0] && weighted==0)
                            for (int i=0;i<N;i++)
                                trace.write(row("%s,%.4f,%.9f,%.9f,%.9f",name,angle[i],y[i],base.pred[i],full.pred[i]));
                    }
                }
            }
        }
    }
    public static void main(String[] args) throws Exception { run(); }
}
