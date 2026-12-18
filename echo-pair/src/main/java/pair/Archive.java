package pair;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class Archive {
    record Block(String run, String month, int file, int gps, double[] scores) {}
    record Epoch(int gps, int count, double[] values) {}
    final List<Block> blocks = new ArrayList<>();
    final List<Epoch> epochs = new ArrayList<>();

    Archive(String prefix) throws IOException {
        var counts = new TreeMap<Integer, Integer>();
        var sums = new HashMap<Integer, double[]>();
        var root = Path.of("data");
        int last = 0;
        for (String line : lines(root.resolve(prefix + "blocks.csv"))) {
            String[] row = line.split(",");
            if (row.length != 11) throw new IOException("Block columns");
            int t = Integer.parseInt(row[3]);
            int file = Integer.parseInt(row[2]);
            if (t <= last || t % 32 != 0 || t / 4096 * 4096 != file ||
                    prefix.isEmpty() == row[1].equals("2019-04")) throw new IOException("Block order/split " + t);
            last = t;
            double[] s = new double[7];
            for (int j=0; j<s.length; j++) {
                s[j] = Double.parseDouble(row[4+j]);
                if (!(Math.abs(s[j]) <= 1)) throw new IOException("Correlation outside range");
            }
            blocks.add(new Block(row[0],row[1],file,t,s));
            int gps = t / 256 * 256;
            counts.merge(gps,1,Integer::sum);
            double[] sum = sums.computeIfAbsent(gps,k -> new double[3]);
            for (int j=0; j<3; j++) sum[j]+=s[j];
        }
        last = 0;
        try (var data = new DataInputStream(new BufferedInputStream(
                Files.newInputStream(root.resolve(prefix + "slides.bin"))))) {
            for (String line : lines(root.resolve(prefix + "epochs.csv"))) {
                String[] row = line.split(",");
                int t = Integer.parseInt(row[0]), n = Integer.parseInt(row[1]);
                if (t <= last || !counts.remove(t,n) || n<1 || n>8) throw new IOException("Epoch " + t);
                last = t;
                double[] v = new double[90], sum = new double[3];
                for (int i=0; i<v.length; i++) {
                    v[i] = data.readDouble();
                    sum[i%3] += v[i];
                }
                for (int j=0; j<3; j++)
                    if (!(Math.abs(v[j]-sums.get(t)[j])<1e-12 && Math.abs(sum[j])<1e-10))
                        throw new IOException("Slide consistency " + t);
                epochs.add(new Epoch(t,n,v));
            }
            if (!counts.isEmpty() || data.read()!=-1 || epochs.isEmpty()) throw new IOException("Profile length");
        }
        if (prefix.isEmpty()) {
            var files = new TreeMap<Integer,Integer>();
            for (String line : lines(root.resolve("files.csv"))) {
                String[] row = line.split(",");
                files.merge(Integer.parseInt(row[2]), row[3].equals("H1") ? 1 : 2,Integer::sum);
            }
            if (files.size()!=30 || files.values().stream().anyMatch(v -> v!=3) ||
                    blocks.stream().anyMatch(b -> !files.containsKey(b.file())))
                throw new IOException("Manifest mismatch");
            var used = new TreeMap<Integer,Integer>();
            for (var b : blocks) used.merge(b.file(),1,Integer::sum);
            for (String line : lines(root.resolve("quality.csv"))) {
                String[] row = line.split(",");
                int t = Integer.parseInt(row[2]);
                if (files.remove(t)==null || used.getOrDefault(t,0)!=Integer.parseInt(row[6]))
                    throw new IOException("Quality count " + t);
            }
            if (!files.isEmpty()) throw new IOException("Missing files");
        }
    }

    static List<String> lines(Path p) throws IOException {
        var rows=Files.readAllLines(p);
        return rows.subList(1,rows.size());
    }
}
