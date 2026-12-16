package meter;

import java.util.*;
import java.nio.file.*;
import java.io.IOException;
import static java.lang.Math.*;

/** Co-occurrence of final population errors under independent row permutations. */
public final class Raw {
    private static final int B = 19999;
    private static final long SEED = 1405627L;
    private static final String[] GROUPS = {"zero","positive","positive_MCM","positive_MCMR"};

    private static final class Block {
        int n, errors, pairs, multiple, bits, opportunities;
        double expected, variance, mean, varMean;

        // The same permutation draw feeds the pooled test and its two protocol subsets.
        void add(int[] masks, int from, int to, int width, int[] margins, SplittableRandom rng,
                 int[] all, int[] part, int[] machine) {
            int size = to - from;
            int[] col = new int[width];
            int sum = 0, ss = 0;
            for (int t = from; t < to; t++) {
                int k = Integer.bitCount(masks[t]);
                sum += k;
                ss += k * k;
                pairs += k * (k - 1) / 2;
                if (k >= 2) multiple++;
                for (int j = 0; j < width; j++) col[j] += (masks[t] >> j) & 1;
            }
            n += size;
            bits += size * width;
            opportunities += size * width * (width-1) / 2;
            errors += sum;
            mean += (double) sum / width;
            varMean += (ss * (double) size - sum * (double) sum) / ((size - 1.) * width * width);
            double mu = 0;
            for (int i = 0; i < width; i++) {
                margins[i] += col[i];
                for (int j = 0; j < i; j++) {
                    double e = col[i] * (double) col[j] / size;
                    mu += e;
                    variance += e * (size - col[i]) * (size - col[j]) / (size * (size - 1.));
                }
            }
            expected += mu;
            if (mu == 0) return;
            // Partial Fisher-Yates gives a fresh uniform subset starting from any permutation.
            int[] positions = new int[size], occupied = new int[size], touched = new int[sum];
            Arrays.setAll(positions, i -> i);
            for (int b = 0; b < B; b++) {
                int count = 0, total = 0;
                for (int length : col) {
                    for (int i = 0; i < length; i++) {
                        int k = i + rng.nextInt(size - i);
                        int row = positions[k];
                        positions[k] = positions[i];
                        positions[i] = row;
                        touched[count++] = row;
                        total += occupied[row]++;
                    }
                }
                for (int row : touched) occupied[row] = 0;
                all[b] += total;
                if (part != null) { part[b] += total; machine[b] += total; }
            }
        }
        void combine(Block b) {
            bits += b.bits; opportunities += b.opportunities;
            n += b.n; errors += b.errors; pairs += b.pairs; multiple += b.multiple;
            expected += b.expected; variance += b.variance;
            mean += b.mean; varMean += b.varMean;
        }
        double rate() { return mean / n; }
        double se() { return sqrt(varMean) / n; }
    }

    private static void report(String filename, StringBuilder text) throws IOException {
        Files.writeString(Path.of("results", "raw_" + filename + ".csv"), text);
    }

    public static void run() throws IOException {
        Files.createDirectories(Path.of("results"));
        var series = new TreeMap<String, TreeMap<Integer,Block>>();
        var tests = new StringBuilder("strata,group,shots,bits,opportunities,errors,multiple,pairs,expected,sd,p_upper,mc_se,replicates,seed\n");
        var loo = new StringBuilder("strata,omit_machine,positive_shots,pairs,expected,p_upper\n");
        var input = Files.readAllLines(Path.of("data/raw_masks.csv"));
        for (int window : new int[]{0,50}) {
            var rng = new SplittableRandom(SEED + window);
            var sums = new Block[GROUPS.length];
            Arrays.setAll(sums, i -> new Block());
            var byMachine = new TreeMap<String,Block>();
            var draws = new TreeMap<String,int[]>();
            int[][] sampled = new int[GROUPS.length][B];
            for (String line : input.subList(1,input.size())) {
                var r = line.split(",",-1);
                int depth = Integer.parseInt(r[3]), shots = Integer.parseInt(r[5]), width = Integer.parseInt(r[6]);
                int[] masks = new int[shots], margins = new int[width];
                if (!r[8].isEmpty()) for (String entry : r[8].split(" ")) {
                    var p = entry.split(":");
                    int row = Integer.parseInt(p[0]), code = Integer.parseInt(p[1]);
                    if (masks[row] != 0 || code <= 0 || code >= (1 << width)) throw new IOException("Invalid mask");
                    masks[row] = code;
                }
                int group = depth == 0 ? 0 : 1;
                int part = switch (r[2]) {
                    case "MCM" -> 2;
                    case "MCMR" -> 3;
                    default -> throw new IOException("Unknown protocol");
                };
                int size = window == 0 ? shots : window;
                if (shots % size != 0) throw new IOException("Incomplete block");
                var row = new Block();
                int[] device = draws.computeIfAbsent(r[0],k -> new int[B]);
                for (int j = 0; j < shots; j += size)
                    row.add(masks,j,j+size,width,margins,rng,sampled[group],group==0 ? null : sampled[part],device);
                if (!Arrays.equals(margins,Arrays.stream(r[7].split(" ")).mapToInt(Integer::parseInt).toArray()))
                    throw new IOException("Marginal mismatch");
                sums[group].combine(row);
                if (group == 1) {
                    sums[part].combine(row);
                    byMachine.computeIfAbsent(r[0],k -> new Block()).combine(row);
                }
                if (window == 0)
                    series.computeIfAbsent(String.join(",",r[0],r[1],r[2]), k -> new TreeMap<>())
                          .computeIfAbsent(depth, k -> new Block()).combine(row);
            }
            String strata = window==0 ? "setting" : "setting_50";
            for (var e : byMachine.entrySet()) {
                var s = e.getValue();
                int[] excluded = draws.get(e.getKey());
                int actual = sums[1].pairs - s.pairs;
                int upper = 0;
                for (int b = 0; b < B; b++) if (sampled[1][b] - excluded[b] >= actual) upper++;
                loo.append(String.format(Locale.ROOT,"%s,%s,%d,%d,%.8f,%.8f\n",strata,e.getKey(),
                        sums[1].n-s.n,actual,sums[1].expected-s.expected,(1.+upper)/(1+B)));
            }
            for (int i = 0; i < GROUPS.length; i++) {
                var s = sums[i];
                double p = (1. + Arrays.stream(sampled[i]).filter(x -> x >= s.pairs).count()) / (1 + B);
                tests.append(String.format(Locale.ROOT,"%s,%s,%d,%d,%d,%d,%d,%d,%.8f,%.8f,%.8f,%.8f,%d,%d\n",
                        strata, GROUPS[i], s.n,s.bits,s.opportunities,s.errors,s.multiple,s.pairs,
                        s.expected,sqrt(s.variance),p,sqrt(p*(1-p)/B),B,SEED+window));
            }
        }
        report("pairs", tests);
        report("omit", loo);
        var effects = new StringBuilder("machine,date,protocol,max_rounds,p0,pmax,delta_pp,se_pp,positive_shots,positive_pairs,expected_pairs\n");
        for (var e : series.entrySet()) {
            var m = e.getValue();
            var z = m.get(0);
            var y = m.lastEntry().getValue();
            var total = new Block();
            m.tailMap(1).values().forEach(total::combine);
            effects.append(String.format(Locale.ROOT,"%s,%d,%.9f,%.9f,%.9f,%.9f,%d,%d,%.9f\n",
                    e.getKey(),m.lastKey(),z.rate(),y.rate(),100*(y.rate()-z.rate()),
                    100*hypot(z.se(),y.se()),total.n,total.pairs,total.expected));
        }
        report("series",effects);
        var light = new TreeMap<String,double[]>();
        for (String line : Files.readAllLines(Path.of("data/raw_light.csv")).subList(1,9)) {
            var r = line.split(",");
            if (Double.parseDouble(r[1])==300)
                light.put(r[0],new double[]{Double.parseDouble(r[2]),Double.parseDouble(r[3])});
        }
        double[] a = light.get("pulse"), b = light.get("continuous");
        double delta = 100*(b[0]-a[0]), se = 100*hypot(a[1],b[1]);
        report("light",new StringBuilder("cliffords,pulse,continuous,delta_pp,se_pp,lo95_pp,hi95_pp\n")
              .append(String.format(Locale.ROOT,"300,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f\n",
                      a[0],b[0],delta,se,delta-1.96*se,delta+1.96*se)));
    }
    public static void main(String[] args) throws IOException { run(); }
}
