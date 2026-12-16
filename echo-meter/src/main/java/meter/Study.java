package meter;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Locale;

/** Recompute all analyses from the small offline tables in data/. */
public final class Study {
    public static void main(String[] args) throws Exception {
        Locale.setDefault(Locale.ROOT);
        Files.createDirectories(Path.of("results"));
        Ion.run();
        Atom.run();
        Trans.run();
        Ibm.run();
        Raw.run();
        Phase.run();
    }
}
