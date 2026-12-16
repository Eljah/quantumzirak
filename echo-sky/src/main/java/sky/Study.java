package sky;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Locale;

public final class Study {
    public static void main(String[] args) throws Exception {
        Locale.setDefault(Locale.ROOT);
        Files.createDirectories(Path.of("results"));
        Optical.run();
        Cubic.run();
        Seasonal.run();
        Alias.run();
        Cavity.run();
        Interferometer.run();
        Links.run();
    }
}
