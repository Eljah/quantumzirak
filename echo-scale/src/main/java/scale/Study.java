package scale;

import java.nio.file.*;
import java.util.Locale;

public final class Study {
    public static void main(String[] args)throws Exception {
        Locale.setDefault(Locale.ROOT);
        Files.createDirectories(Path.of("results"));
        Cost.main(args);
        Replicate.main(args);
        Truncation.main(args);
        Realtime.main(args);
        Sizes.main(args);
        Floor.main(args);
    }
}
