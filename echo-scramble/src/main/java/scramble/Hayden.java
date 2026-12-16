package scramble;

import java.io.IOException;
import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;

/** Teleportation from published plot data. No random samples or synthetic shots. */
public final class Hayden {
    private static final double LIMIT = 2.0 / 3;
    private static List<String[]> input(String name, int size) throws IOException {
        List<String[]> rows = Files.readAllLines(Path.of("data", "hayden_" + name + ".csv"))
                .stream().skip(1).map(x -> x.split(",")).toList();
        if (rows.size() != size) throw new IOException("Unexpected row count in " + name);
        return rows;
    }
    private static PrintWriter output(String name, String header) throws IOException {
        PrintWriter w = new PrintWriter(Files.newBufferedWriter(Path.of("results", "hayden_" + name + ".csv")));
        w.println(header);
        return w;
    }
    private static double num(String[] row, int i) {
        double x = Double.parseDouble(row[i]);
        if (!(x >= 0 && x <= 1)) throw new IllegalArgumentException(row[i]);
        return x;
    }
    // Negativity of normalized Choi state of the accepted branch.
    private static double negativityFloor(double f, int d) {
        return Math.max(0, ((d+1)*f-2)/2);
    }
    private static void sweep() throws IOException {
        try (var w = output("sweep", "circuit,parameter,P,F_mean,N,joint,F_success,gap_vs_EB,neg_floor,otoc_expression")) {
            for (var row : input("sweep", 10)) {
                double p = num(row, 2), n = num(row, 4);
                double q = (p + n / 2) / 3;
                w.printf(Locale.ROOT, "%s,%.2f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f%n",
                    row[0], num(row, 1), p, num(row, 3), n, q, q/p, q/p-LIMIT, negativityFloor(q/p, 2), 4*p*p/(n*n));
            }
        }
    }
    // For fixed fidelities, extrema of this fractional linear function occur
    // at vertices of the interval box for the 6 success probabilities.
    private static double weighted(List<String[]> rows, int mask, int fidelityColumn) {
        double den = 0, joint = 0;
        for (int i = 0; i < rows.size(); i++) {
            var row = rows.get(i);
            double p = num(row, mask < 0 ? 2 : 3 + ((mask >> i) & 1));
            den += p;
            joint += p * num(row, fidelityColumn);
        }
        return joint / den;
    }
    private static void pairs() throws IOException {
        var rows = input("pairs", 24);
        try (var w = output("pairs", "route,P,F_mean,F_success,gap_vs_EB,box_min,box_max,neg_floor,neg_floor_box,F_Z,F_Y,F_X")) {
            for (String route : List.of("U34","U25","U16","C34")) {
                var group = rows.stream().filter(r -> r[0].equals(route)).toList();
                if (group.size() != 6) throw new IOException("Missing route " + route);
                double p = group.stream().mapToDouble(r -> num(r, 2)).average().orElseThrow();
                double f = group.stream().mapToDouble(r -> num(r, 5)).average().orElseThrow();
                double fw = weighted(group, -1, 5), min = 1, max = 0;
                for (int m = 0; m < 64; m++) {
                    min = Math.min(min, weighted(group, m, 6));
                    max = Math.max(max, weighted(group, m, 7));
                }
                w.printf(Locale.ROOT, "%s,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f", route, p, f, fw, fw-LIMIT, min, max,
                    negativityFloor(fw, 2), negativityFloor(min, 2));
                for (String b : List.of("Z", "Y", "X")) {
                    var basis = group.stream().filter(r -> r[1].startsWith(b)).toList();
                    if (basis.size() != 2) throw new IOException("Missing basis " + b);
                    w.printf(Locale.ROOT, ",%.7f", weighted(basis, -1, 5));
                }
                w.println();
            }
        }
    }

    // Extreme eigenvalues of Hermitian A via a centered cubic.
    private static double[] extremes(double[][] re, double[][] im) {
        double mean = (re[0][0]+re[1][1]+re[2][2])/3;
        double s = 0, prodRe = 1, prodIm = 0;
        double[] d = new double[3], norm = new double[3];
        for (int i = 0; i < 3; i++) {
            int j = (i+1)%3;
            double x = re[i][j], y = im[i][j];
            d[i] = re[i][i] - mean;
            norm[i] = x*x+y*y;
            s += d[i]*d[i] + 2*norm[i];
            double temp = prodRe*x - prodIm*y;
            prodIm = prodRe*y + prodIm*x;
            prodRe = temp;
        }
        double det = d[0]*d[1]*d[2]+2*prodRe-d[0]*norm[1]-d[1]*norm[2]-d[2]*norm[0];
        double p = Math.sqrt(s/6);
        if (p < 1e-14) return new double[]{mean, mean};
        double phi = Math.acos(Math.max(-1, Math.min(1, det/(2*p*p*p)))) / 3;
        return new double[]{mean + 2*p*Math.cos(phi+2*Math.PI/3), mean + 2*p*Math.cos(phi)};
    }
    private static void qutrit() throws IOException {
        var rows = input("qutrit", 12);
        // Powers of omega for psi_4,...,psi_12 as labeled in Blok Fig. 5c.
        int[][] phases = {{0,0,0},{0,2,1},{0,1,2},{0,1,0},{1,0,0},{0,0,1},{0,2,0},{2,0,0},{0,0,2}};
        try (var w = output("qutrit", "circuit,F_mean,basis_min,eigen_min,eigen_max,basis_max,lower_gap_vs_EB,neg_floor")) {
            for (int col : new int[]{1,2}) {
                double[][] re = new double[3][3], im = new double[3][3];
                double[] f = new double[12];
                double lo = 0, hi = 0;
                for (int k = 0; k < 12; k++) {
                    if (Integer.parseInt(rows.get(k)[0]) != k+1) throw new IOException("State order");
                    f[k] = num(rows.get(k), col);
                    if (k < 3) re[k][k] += f[k]/4;
                    else for (int i=0; i<3; i++) for (int j=0; j<3; j++) {
                        double a = (phases[k-3][i] - phases[k-3][j])*2*Math.PI/3;
                        re[i][j] += f[k]*Math.cos(a)/12;
                        im[i][j] += f[k]*Math.sin(a)/12;
                    }
                    if (k % 3 == 2) {
                        lo += Math.min(f[k], Math.min(f[k-1], f[k-2]))/4;
                        hi += Math.max(f[k], Math.max(f[k-1], f[k-2]))/4;
                    }
                }
                double[] e = extremes(re, im);
                w.printf(Locale.ROOT, "%s,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f%n", col==1 ? "scramble" : "identity",
                    Arrays.stream(f).average().orElseThrow(), lo, e[0], e[1], hi, e[0]-.5, negativityFloor(e[0], 3));
            }
        }
    }
    public static void main(String[] args) throws IOException {
        Files.createDirectories(Path.of("results"));
        sweep();
        pairs();
        qutrit();
    }
}
