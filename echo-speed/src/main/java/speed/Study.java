package speed;
import java.nio.file.*;
public final class Study {
    public static void main(String[] args)throws Exception{
        Files.createDirectories(Path.of("results"));
        Neutrons.run();
        Separation.run();
        Rates.run();
        Mag.run();
        Geo.run();
    }
}
