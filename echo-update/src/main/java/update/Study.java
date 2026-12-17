package update;
import java.nio.file.*;
import java.util.Locale;
public final class Study {
    public static void main(String[] args)throws Exception{
        Locale.setDefault(Locale.ROOT);
        Files.createDirectories(Path.of("results"));
        Qnl.run(); Rabi.run(); Frequency.run();
        Alignment.run();
        Huard.run();
        Blok.run();
        Minev.run();
        Sound.run();
        System.out.println("Rebuilt update tables");
    }
}
