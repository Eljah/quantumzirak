package power;
import java.nio.file.*;
import java.util.Locale;
public final class Study {
    public static void main(String[] args)throws Exception{
        Locale.setDefault(Locale.ROOT);
        Files.createDirectories(Path.of("results"));
        Spectrum.run();
        Memory.run();
        Late.run();
        Variance.run();
        Outcomes.run();
    }
}
