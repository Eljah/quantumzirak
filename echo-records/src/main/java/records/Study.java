package records;

import java.util.Locale;
import java.nio.file.*;

public final class Study {
    public static void main(String[] args) throws Exception {
        Locale.setDefault(Locale.ROOT);
        Files.createDirectories(Path.of("results"));
        Nquire.main(args);
        Cats.main(args);
        Joint.main(args);
        Dependence.main(args);
        Photon.main(args);
        Spin.main(args);
        Archive.main(args);
        Ions.main(args);
    }
}
