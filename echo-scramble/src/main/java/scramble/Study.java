package scramble;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Locale;

public final class Study {
    public static void main(String[] args) throws Exception {
        Locale.setDefault(Locale.ROOT);
        Files.createDirectories(Path.of("results"));
        Paths.main(args);
        Exact.main(args);
        Tests.main(args);
        Local.main(args);
        Control.main(args);
        Single.main(args);
        Many.main(args);
        Hayden.main(args);
        Otoc.main(args);
    }
}
