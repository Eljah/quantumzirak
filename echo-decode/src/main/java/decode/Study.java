package decode;

import java.nio.file.*;
import java.util.Locale;

public final class Study {
    public static void main(String[] args)throws Exception {
        Locale.setDefault(Locale.ROOT);
        Files.createDirectories(Path.of("results"));
        Willow.main(args);
        Monitored.main(args);
        Coherent.main(args);
        Subsets.main(args);
    }
}
