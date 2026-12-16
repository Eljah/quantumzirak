package sync;

import java.io.BufferedInputStream;
import java.io.IOException;
import java.io.InputStream;
import java.io.PrintStream;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.DigestInputStream;
import java.security.MessageDigest;
import java.util.HexFormat;
import java.util.Locale;
import java.util.zip.ZipEntry;
import java.util.zip.ZipFile;

/** Trial-wise settings of ETH Zürich, doi:10.3929/ethz-c-000797430. Java 17. */
public final class EthImport {
    private static final String DIR = "Experimental Randomness Amplification dataset & analysis/data_analysis/data/";
    private static final int HEADER = 128, BYTES = 1 << 24, ROUNDS = 4 * BYTES;
    private static final String[] NAMES = "004745 011207 013626 020045 022506 024924 031342 033800 040216 042634 045049 051509 053924 060342 062758 065216 071633 074052 080509 082927".split(" ");
    private static final String[] NODES = {"Aphrodite", "Bacchus"};

    // For each node in order: 20 raw files, followed by the converted settings file.
    private static final String[] SHA = {
        "e35b0777d233dc70f71d8ea69cfd2b53cc6748c89d94c6278a48c536a3521309",
        "bbdcd9cc2f65f4fe4b6d848f41d0bf008cafcdc074f4352926a2c52e4e6d4dff",
        "0fb9d30405949195ac61cc97ae131345a18c05916b913b8b7bb2d13b7c3f2f1d",
        "fc34790249c477c3702b897cd277d22b09042bd710dac6e7c297f4a02e9c90ab",
        "d44a04678a2968b66570729daa65ce2a90e494c1e909d15ba849f22f1c298129",
        "785d4f98b2ebbada1b1211a0258dc38152fc0feb59e0ba3e9fc964a00be0a22b",
        "4321c43a4473e86f49a43b32705669047c7e426b952544a6e7bf853fec7f3535",
        "6f1e63834d5d4cf03e3d165cedbaa175a689fae852fc55b73f6c579efe70f987",
        "84e877c2dc9bf8f7d3bff53b2ef0764173317e82bdea059b151449e406afbd79",
        "80a912811069293712e385a4bd51def8e13e6675e926aaff9547f2ec60f8ecef",
        "a3dc75f125682f0b9908dfd116bb5e104a408fdd6e0f2eb2c15a55c19bca7f4b",
        "0b94483ee7dc9d3396097b0c64ea299d080fa0732b2ce7a48993575d9652332b",
        "c7cc72cd78471b62857c41c2abb3bff1426d7af4ea8c74b9c05ef4a70079c315",
        "fdcd2f2533e6b2a12cea5f8969e6f3f26c895e33a489174d6de69584c79120e1",
        "e5371b7af2ab4ca62b9de4e3dc03f60fd3b845ba42f18315ba679b271224244e",
        "e018db5f59854802405f1bf82e8790cd8dc26fa9e273fd5682525ccd34f73f8c",
        "3fcf081bbddb9957f357a1847bdaf19f909559756df866990f29e0bbfd5c9036",
        "e3dbe37e9cbf1b6ffa455dedb13147ed945e8b5f759d97f9c2bb745365413c67",
        "8a7275d199d6bca00604c4d3efb4fe7dfc4a76beea2cde3e16cb57ef9fd00f23",
        "34130987bf04f5942a136bc0340f67c9e7ffb50bf627e0a7a71bd309ea3ef926",
        "9b9ddee7a2ce423031dfc5ec4fddccef252c592d94918f3d2016a8e22dbe2fc0",
        "34b9eebed9bbc4a5c354b149cf1b8f968b041fd2dafecea23548703b6fb96b84",
        "4799bfedcf32269c1d53515b1db62cf37bc54e29b756936d3b4337f4dce2fa63",
        "170e7f6268ba20df452ff06a2a184372135b648ad668125c0fd7f8aadd864c51",
        "8c8390d4ccc0fab7a5bfcca80f694672d3025e01ec0d617dd65c8eb06750f5e3",
        "8abace902b477f570208c86e56fdca3d45e42290138d19f70e26e744c0c6e57e",
        "385f412a3f07ad3514aa5d794152a86d247d0645cda84fcbc635fc74e11c71e1",
        "71d5ceb91226deaad378711ce9ca4a762a0616eade6e9c1cc315003124953085",
        "99dceb9f3b8b1fe4fcc26cade93a3aff4be7d361bc9820ae3d4817b038d676fc",
        "73cc498917c30330ea74b164f0f64a3b5114651380a9024dec48da01ac1f4e15",
        "7e38f367a69691bb17b709d9ce21573d04e7b2d0964af53dd1df14b7c9c04eab",
        "7debc120dad6c308dfc1bbaeedf2b289017f528a2e27af5016abb10f4aace3be",
        "a52254ee45540bbf31f69e38903b8539e50b9f01b65c4d548e03aa6d7ef8fb50",
        "7c77098c2995dbbae4f354079e974ed0b9cee74bd67406690a052d0ce863c70f",
        "259f9e879a06207225df6d854ad26377465d64bc9edd53f3342fb077e4437840",
        "389cc23ed4d1ca32aba6cb0dd87ac5a0bbeaaa9f94ca35e0241039da16c0949a",
        "faaa2b529d03cc63dcafb6a9b0feae93e34c552134dccb643b7100ea26c705d5",
        "50cfb7624caef146e29280edab79b8bcdff804401c9f3b148dac02ef1d80fa2c",
        "cc58459692d06095905ff820fd8367d93857053ef452c1efb6bcfe7582c8be22",
        "23c708698b7a158dd962576e4f84175db5d0e584253b09d135f3bf8be9964f5b",
        "dcd6ac9bd36029c7b88ac0e9c2f25ab19a4c074d9448064e1f330eeec1c7aed8",
        "2ac9186b10745d3d135371239df61b36d543294364129949bf40757d8e085d8d",
    };

    private final Path source;
    private final ZipFile zip;

    private EthImport(Path source, ZipFile zip) {
        this.source = source;
        this.zip = zip;
    }

    private InputStream open(String file) throws IOException {
        if (zip == null) return Files.newInputStream(source.resolve(file));
        ZipEntry entry = zip.getEntry(DIR + file);
        if (entry == null) throw new IOException("Missing ZIP member " + DIR + file);
        return zip.getInputStream(entry);
    }

    private static String hash(byte[] bytes) throws Exception {
        return HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(bytes));
    }

    private static void check(boolean condition, String message) throws IOException {
        if (!condition) throw new IOException(message);
    }

    private byte[] raw(int node, int block) throws Exception {
        String name = NODES[node] + "/" + NAMES[block];
        byte[] bytes = new byte[HEADER + 2 * BYTES];
        try (InputStream input = open(name)) {
            check(input.readNBytes(bytes, 0, bytes.length) == bytes.length && input.read() == -1, name);
        }
        check(hash(bytes).equals(SHA[21 * node + block]), "SHA-256 " + name);
        check(bytes[0] == (byte) 0x93 && new String(bytes,1,5,StandardCharsets.US_ASCII).equals("NUMPY")
                && bytes[6] == 1 && bytes[7] == 0
                && ByteBuffer.wrap(bytes).order(ByteOrder.LITTLE_ENDIAN).getShort(8) == HEADER - 10, name);
        String dict = new String(bytes, 10, HEADER - 10, StandardCharsets.US_ASCII);
        check(dict.contains("'<u4'") && dict.contains("(8388608,)") && dict.contains("False"), name);
        for (int j = HEADER + BYTES; j < bytes.length; j++) {
            check(bytes[j] == 0, name);
        }
        return bytes;
    }

    // Julia 1.12 serialization of these exact two BitVectors only. Never execute archive code.
    private DigestInputStream reference(int node) throws Exception {
        String name = "inputs_" + NODES[node] + ".dat";
        DigestInputStream input = new DigestInputStream(new BufferedInputStream(open(name)),
                MessageDigest.getInstance("SHA-256"));
        byte[] h = input.readNBytes(37);
        check(h.length == 37 && new String(h, 12, 8, StandardCharsets.US_ASCII).equals("BitArray")
                && ByteBuffer.wrap(h).order(ByteOrder.LITTLE_ENDIAN).getInt(33) == ROUNDS * 20 / 64,
                "Julia prefix " + name);
        return input;
    }

    private static void finish(DigestInputStream input, int node) throws Exception {
        byte[] tail = input.readNBytes(17);
        check(tail.length == (node == 0 ? 16 : 8) && tail[0] == 0x31
                && ByteBuffer.wrap(tail).order(ByteOrder.LITTLE_ENDIAN).getInt(1) == ROUNDS * 20,
                "Julia suffix " + NODES[node]);
        check(HexFormat.of().formatHex(input.getMessageDigest().digest()).equals(SHA[21*node+20]),
                "SHA-256 reference " + NODES[node]);
    }

    // Compare the whole original Julia vector with the conversion starting at file byte 0.
    // Each 128-trial packet is reversed. Four settings per raw byte at positions 7,5,3,1.
    private static void audit(byte[] raw, InputStream input, int node) throws Exception {
        byte[] ref = new byte[BYTES/2];
        check(input.readNBytes(ref, 0, ref.length) == ref.length, "Truncated reference");
        for (int j = 0; j < ref.length; j++) {
            int k = (2*j) ^ 31;
            int v = (raw[k] & 255) | ((raw[k-1] & 255) << 8);
            int packed = 0;
            for (int b = 0; b < 8; b++) packed |= ((v >>> (b*2+1)) & 1) << b;
            check((byte)(node == 0 ? packed : ~packed) == ref[j], "Unexpected converted settings");
        }
    }

    // Index of each count is x y a b. Bob's input and outcome flip as in the archive.
    private static byte[] extract(byte[] a, byte[] b, long[] counts, long[] asStored, byte[] headerPairs) {
        byte[] result = new byte[BYTES];
        for (int k = 0; k < HEADER + BYTES; k++) {
            int x = a[k] & 255, y = (~b[k]) & 255;
            int settings = 0;
            for (int shift = 0; shift < 8; shift += 2) {
                int valueA = (x >>> shift) & 3, valueB = (y >>> shift) & 3;
                int xy = (valueA & 2) | (valueB >>> 1);
                int cell = (xy << 2) | ((valueA & 1) << 1) | (valueB & 1);
                if (k >= HEADER) counts[cell]++;
                if (k < BYTES) asStored[cell]++;
                settings = (settings << 2) | xy;
            }
            if (k >= HEADER) result[(k-HEADER) ^ 31] = (byte)settings;
            else headerPairs[k ^ 31] = (byte)settings;
        }
        return result;
    }

    private static void summarize(PrintStream out, String label, long[] counts) {
        double chsh = 0;
        long equal = 0, n = 0;
        out.print(label);
        for (long value : counts) out.print("," + value);
        for (int j = 0; j < 16; j += 4) {
            long same = counts[j] + counts[j+3], different = counts[j+1] + counts[j+2];
            if (j == 0 || j == 12) equal += same + different;
            n += same + different;
            chsh += (j == 12 ? -1 : 1) * (double)(same - different)/(same + different);
        }
        out.printf(Locale.ROOT,",%d,%d,%.12f%n", n, equal, chsh);
    }

    private void run(Path target, Path diagnostic) throws Exception {
        Files.createDirectories(target);
        if (diagnostic != null) {
            Files.createDirectories(diagnostic);
            check(!Files.isSameFile(target, diagnostic), "Use separate directories for the two variants");
        }
        long[] counts = new long[16], asStored = new long[16];
        try (DigestInputStream left = reference(0); DigestInputStream right = reference(1)) {
            for (int block = 0; block < NAMES.length; block++) {
                byte[] a = raw(0, block), b = raw(1, block);
                audit(a, left, 0);
                audit(b, right, 1);
                byte[] prefix = new byte[HEADER];
                byte[] output = extract(a, b, counts, asStored, prefix);
                String name = String.format(Locale.ROOT, "%02d.bin", block + 1);
                Files.write(target.resolve(name), output);
                if (diagnostic != null) {
                    // Reproduce the 512 spurious trials and the missing final 512 settings.
                    System.arraycopy(output, 0, output, HEADER, output.length - HEADER);
                    System.arraycopy(prefix, 0, output, 0, HEADER);
                    Files.write(diagnostic.resolve(name), output);
                }
            }
            finish(left, 0);
            finish(right, 1);
        }
        System.out.print("source");
        for (int k = 0; k < 16; k++) System.out.print(",xyab_" + Integer.toBinaryString(k | 16).substring(1));
        System.out.println(",trials,equal_settings,chsh");
        summarize(System.out,"file_offset_0",asStored);
        summarize(System.out,"after_npy_header",counts);
    }

    public static void main(String[] args) throws Exception {
        if (args.length < 2 || args.length > 3) throw new IllegalArgumentException("EthImport <ETH.zip or data directory> <packed directory> [diagnostic directory]");
        Path source = Path.of(args[0]);
        try (ZipFile zip = Files.isDirectory(source) ? null : new ZipFile(source.toFile())) {
            new EthImport(source, zip).run(Path.of(args[1]), args.length == 3 ? Path.of(args[2]) : null);
        }
    }
}
