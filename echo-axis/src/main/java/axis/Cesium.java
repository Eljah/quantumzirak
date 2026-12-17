package axis;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;

import static java.lang.StrictMath.*;

/** Schultze et al. Sensors 23, 6866. Polar-angle groups, not individual markers, are held out. */
public final class Cesium {
    private static final int N = 7;
    private static final String[] BASE = {"", "", "gain", "quadratic", "", "bias"};
    private static final double[][] X = new double[N][7];

    static {
        for (int i = 0; i < N; i++) {
            double a = toRadians(15*i);
            X[i] = new double[]{1, cos(2*a), sin(2*a), cos(a), sin(a), cos(4*a), sin(4*a)};
        }
    }

    private static String line(String fmt, Object... args) {
        return String.format(Locale.ROOT, fmt + "\n", args);
    }

    private static double dot(double[] a, double[] b) {
        double sum = 0;
        for (int i = 0; i < a.length; i++) sum += a[i]*b[i];
        return sum;
    }

    private static double[] col(int k) {
        double[] out = new double[N];
        for (int i = 0; i < N; i++) out[i] = X[i][k];
        return out;
    }

    // Reorthogonalized QR in the requested column order. Mask the omitted row.
    private static double[] fit(double[] y, int p, boolean h4, int omit) {
        int n = p + (h4 ? 2 : 0);
        double[][] q = new double[n][], r = new double[n][n];
        double[] z = new double[n], b = new double[7];
        for (int j = 0; j < n; j++) {
            q[j] = col(j < p ? j : 5+j-p);
            if (omit >= 0) q[j][omit] = 0;
            for (int pass = 0; pass < 2; pass++) {
                for (int k = 0; k < j; k++) {
                    double h = dot(q[j], q[k]);
                    r[k][j] += h;
                    for (int i = 0; i < N; i++) q[j][i] -= h*q[k][i];
                }
            }
            r[j][j] = sqrt(dot(q[j],q[j]));
            if (r[j][j] < 1e-10) throw new IllegalStateException("rank");
            for (int i = 0; i < N; i++) q[j][i] /= r[j][j];
            z[j] = dot(q[j], y);
        }
        for (int j = n-1; j >= 0; j--) {
            double a = z[j];
            for (int k = j+1; k < n; k++) a -= r[j][k]*z[k];
            z[j] = a/r[j][j];
            b[j < p ? j : 5+j-p] = z[j];
        }
        return b;
    }

    private static double[] residual(double[] y, double[] b) {
        double[] out = new double[N];
        for (int i = 0; i < N; i++) out[i] = y[i] - dot(X[i], b);
        return out;
    }

    private static double strength(int p) {
        double[] u = residual(col(5), fit(col(5), p, false, -1));
        double[] v = residual(col(6), fit(col(6), p, false, -1));
        return sqrt((dot(u,u)+dot(v,v)-hypot(dot(u,u)-dot(v,v),2*dot(u,v)))/2);
    }

    private static double rms(double[] e) {
        return sqrt(dot(e,e)/N);
    }

    private record Tick(int fig, String unit, double x, double y) {}
    private static double decode(List<Tick> all, int fig, String unit, double point) {
        double sx=0, sy=0, sxx=0, sxy=0, n=0;
        for (Tick t: all) if (t.fig == fig && unit.equals(t.unit)) {
            sx+=t.x; sy+=t.y; sxx+=t.x*t.x; sxy+=t.x*t.y; n++;
        }
        return sy/n + (point-sx/n)*(n*sxy-sx*sy)/(n*sxx-sx*sx);
    }

    private static double mean(double[] y) {
        return Arrays.stream(y).average().orElseThrow();
    }

    private static double median(double[] a) {
        double[] b = a.clone();
        Arrays.sort(b);
        return (b[(b.length-1)/2]+b[b.length/2])/2;
    }

    private static double centeredStrength(double[][] markers, double[][] xi, double[] shift) {
        double[] change = new double[N];
        for (int i = 0; i < N; i++) {
            double sum = 0, adj = 0, n = 0;
            for (int j = 0; j < markers[i].length; j++) {
                if (abs(xi[i][j]-135) <= 5) {
                    sum += markers[i][j];
                    adj += markers[i][j]+shift[i];
                    n++;
                }
            }
            if (n == 0) throw new IllegalStateException("no common reference");
            double before = mean(markers[i]) - sum/n;
            double after = mean(markers[i]) + shift[i] - adj/n;
            change[i] = after-before;  // matching to 45 deg adds only a common constant
        }
        return rms(change);
    }

    public static void run() throws IOException {
        Files.createDirectories(Path.of("results"));
        List<Tick> ticks = new ArrayList<>();
        for (String s: Files.readAllLines(Path.of("data/cs_ticks.csv")).subList(1,31)) {
            String[] a = s.split(",");
            ticks.add(new Tick(Integer.parseInt(a[0]), a[1], Double.parseDouble(a[2]), Double.parseDouble(a[3])));
        }
        StringBuilder points = new StringBuilder("figure,theta_deg,pdf_index,xi_deg,freq_Hz\n");
        StringBuilder groups = new StringBuilder("figure,theta_deg,n,mean_Hz,median_Hz,range_Hz,mean_minus_ref_Hz\n");
        StringBuilder fits = new StringBuilder("figure,stat,background,df_with4,min_singular,c4_Hz,s4_Hz,amp4_Hz,rms_base_Hz,rms_fit_Hz,loo_base_Hz,loo_fit_Hz\n");
        StringBuilder pred = new StringBuilder("figure,theta_deg,mean_Hz,quadratic_loo_Hz,quadratic_plus4_loo_Hz\n");
        StringBuilder ctrl = new StringBuilder("input,c4_Hz,s4_Hz,amplitude_Hz,rms_change_after_reference_Hz\n");
        List<String> records = Files.readAllLines(Path.of("data/cs_marks.csv"));
        for (int fig: new int[]{8,9}) {
            double[][] hz = new double[N][], xi = new double[N][];
            double[] means = new double[N], medians = new double[N];
            for (int i = 0; i < N; i++) {
                List<Double> y = new ArrayList<>(), x = new ArrayList<>();
                double ref = 0, nr = 0;
                for (String s: records) if (s.startsWith(fig+","+(i*15)+",")) {
                    String[] a = s.split(",");
                    double u = decode(ticks,fig,"deg",Double.parseDouble(a[3]));
                    double v = decode(ticks,fig,"Hz",Double.parseDouble(a[4]));
                    x.add(u); y.add(v);
                    if (abs(u-135) <= 5) { ref+=v; nr++; }
                    points.append(line("%d,%d,%s,%.7f,%.7f",fig,i*15,a[2],u,v));
                }
                xi[i] = x.stream().mapToDouble(Double::doubleValue).toArray();
                hz[i] = y.stream().mapToDouble(Double::doubleValue).toArray();
                means[i] = mean(hz[i]); medians[i] = median(hz[i]);
                double span = Arrays.stream(hz[i]).max().orElseThrow()-Arrays.stream(hz[i]).min().orElseThrow();
                groups.append(line("%d,%d,%d,%.7f,%.7f,%.7f,%.7f",fig,15*i,y.size(),means[i],medians[i],span,means[i]-ref/nr));
            }
            for (double[] values: new double[][]{means,medians}) {
                for (int p: new int[]{2,3,5}) {
                    double[] b = fit(values,p,false,-1), c = fit(values,p,true,-1);
                    double[] e = new double[N], f = new double[N];
                    for (int i = 0; i < N; i++) {
                        e[i] = values[i] - dot(X[i],fit(values,p,false,i));
                        if (p < 5) f[i] = values[i] - dot(X[i],fit(values,p,true,i));
                        if (values == means && p == 3) pred.append(line("%d,%d,%.7f,%.7f,%.7f",
                                fig,15*i,values[i],values[i]-e[i],values[i]-f[i]));
                    }
                    fits.append(line("%d,%s,%s,%d,%.8f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%s",
                            fig,values==means ? "mean" : "median", BASE[p],N-p-2,strength(p),
                            c[5],c[6],hypot(c[5],c[6]),rms(residual(values,b)),rms(residual(values,c)),rms(e),
                            p == 5 ? "NA" : String.format(Locale.ROOT,"%.7f",rms(f))));
                }
            }
            if (fig == 8) {
                double[] b = fit(means,3,true,-1);
                for (int j: new int[]{5,6}) {
                    double[] shift = col(j), sample = means.clone();
                    for (int i = 0; i < N; i++) sample[i] += shift[i];
                    double[] c = fit(sample,3,true,-1);
                    double a = c[5]-b[5], d = c[6]-b[6];
                    ctrl.append(line("%s,%.8f,%.8f,%.8f,%.8f", j==5 ? "unit_cos" : "unit_sin",
                            a,d,hypot(a,d),centeredStrength(hz,xi,shift)));
                }
                // A fitted, purely linear coil response gives a nonlinear field modulus.
                double[] square = Arrays.stream(means).map(v -> v*v).toArray();
                double[] k = fit(square,3,false,-1), model = new double[N];
                for (int i = 0; i < N; i++) model[i] = sqrt(dot(X[i],k));
                double[] c = fit(model,3,true,-1);
                ctrl.append(line("linear_coils,%.8f,%.8f,%.8f,NA",c[5],c[6],hypot(c[5],c[6])));
            }
        }
        Files.writeString(Path.of("results/cs_points.csv"),points);
        Files.writeString(Path.of("results/cs_groups.csv"),groups);
        Files.writeString(Path.of("results/cs_fits.csv"),fits);
        Files.writeString(Path.of("results/cs_predictions.csv"),pred);
        Files.writeString(Path.of("results/cs_controls.csv"),ctrl);
    }
}
