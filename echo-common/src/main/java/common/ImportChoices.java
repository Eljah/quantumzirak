package common;

import java.io.*;
import java.nio.file.*;
import java.security.MessageDigest;
import java.util.*;
import java.util.zip.InflaterInputStream;

/** Convert the published CURBy-Q bodies to sufficient summaries and null draws. */
public class ImportChoices {
    static final int N = 15_000_000, R = 19_999;
    static final double[][] nulls = new double[2][R];
    static final SplittableRandom random = new SplittableRandom(27001L);

    static String hash(String method, byte[] bytes) throws Exception {
        return HexFormat.of().formatHex(MessageDigest.getInstance(method).digest(bytes));
    }

    public static void main(String[] args) throws Exception {
        Locale.setDefault(Locale.ROOT);
        try (PrintWriter out = new PrintWriter("data/settings.csv");
             DataOutputStream stream = new DataOutputStream(new BufferedOutputStream(
                     Files.newOutputStream(Path.of("data/qr_random.bin"))))) {
            out.println("round,n,inject,shift,groups,mean_q,equals,constant,variance_sum");
            for (String line : Files.readAllLines(Path.of("data/rounds.csv")).subList(1,25)) {
                String[] f = line.split(",");
                int id = Integer.parseInt(f[0]);
                byte[] body = Files.readAllBytes(Path.of(args[0],f[2]));
                if (!hash("SHA3-512",body).equals(f[10])) throw new IOException("body "+id);
                byte[] raw;
                try (var in = new InflaterInputStream(new ByteArrayInputStream(Base64.getDecoder().decode(body)))) {
                    raw = in.readAllBytes();
                }
                if (raw.length != 4*Integer.parseInt(f[7]) || !hash("SHA-256",raw).equals(f[11])
                    || N!=Integer.parseInt(f[6])) throw new IOException("record "+id);
                int[] a = new int[N/16], b = new int[N/16];
                for (int i=0; i<N; i++) {
                    a[i/16] |= (raw[4*i]-1) << (i%16);
                    b[i/16] |= (raw[4*i+1]-1) << (i%16);
                }
                for (int n : new int[]{16,256,4096}) analyze(out,id,n,0,a,b);
                var add = new SplittableRandom(27100L+id);
                int sign = 0;
                for (int i=0; i<N; i++) {
                    if (i%256 == 0) sign = add.nextInt(2);
                    if (add.nextInt(100)==0) {
                        int m=1<<(i%16);
                        b[i/16] = (b[i/16]&~m) | ((a[i/16] ^ -sign)&m);
                    }
                }
                analyze(out,id,256,1,a,b);
                System.out.println("CURBy "+id);
            }
            for (double[] draws : nulls) for (double d : draws) stream.writeDouble(d);
            if (out.checkError()) throw new IOException("settings.csv");
        }
    }

    // 16-bit words, correlation from the number of differing positions.
    static void analyze(PrintWriter out,int id,int n,int inject,int[] a,int[] b) {
        int groups=N/(16*n), w=n/16;
        double[] mean = new double[16], scores = new double[16];
        long[] eq = new long[16], constant = new long[16];
        int[] ca = new int[16], cb = new int[16];
        double variance = 0;
        for (int g=0; g<groups; g++) {
            int base=g*16*w;
            Arrays.fill(ca,0);
            Arrays.fill(cb,0);
            for (int j=0; j<16*w; j++) {
                ca[j/w]+=Integer.bitCount(a[base+j]);
                cb[j/w]+=Integer.bitCount(b[base+j]);
            }
            double center=0;
            for (int s=0; s<16; s++) {
                double sum=0;
                for (int i=0; i<16; i++) {
                    int j=(i+s)&15, d=0;
                    for (int k=0; k<w; k++) d+=Integer.bitCount(a[base+i*w+k]^b[base+j*w+k]);
                    eq[s]+=n-d;
                    double x=2*ca[i]-n, y=2*cb[j]-n, z=n-2*d;
                    double den=(n*n-x*x)*(n*n-y*y);
                    if (den==0) constant[s]++;
                    else sum+=(n-1)*(n*z-x*y)*(n*z-x*y)/den;
                }
                scores[s]=sum/16;
                center+=scores[s]/16;
                mean[s]+=scores[s]/groups;
            }
            for (int s=0; s<16; s++) {
                scores[s]-=center;
                variance+=scores[s]*scores[s]/16;
            }
            // Add independent shifts to the same Monte Carlo replicates across groups.
            if (n==256) {
                double[] draws=nulls[inject];
                for (int m=0; m<R; m++) draws[m]+=scores[random.nextInt(16)];
            }
        }
        for (int s=0; s<16; s++)
            out.printf("%d,%d,%d,%d,%d,%.14f,%d,%d,%.14f%n",id,n,inject,s,groups,
                    mean[s],eq[s],constant[s],variance);
    }
}
