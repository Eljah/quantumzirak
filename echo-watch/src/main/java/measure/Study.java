package measure;

import java.nio.file.*;
import java.util.Locale;

public final class Study {
    public static void main(String[] args) throws Exception {
        Locale.setDefault(Locale.ROOT);
        Files.createDirectories(Path.of("results"));
        Weak.main(args);
        Fine.main(args);
        Replicate.main(args);
        Holdout.main(args);
        Flight.main(args);
        Zeno.main(args);
        Reverse.main(args);
        Eraser.main(args);
    }
}
