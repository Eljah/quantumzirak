package sidere;
import java.nio.file.*;
public final class Study {
    public static void main(String[] args) throws Exception {
        Files.createDirectories(Path.of("results"));
        Transfer.run();
        Pairs.run();
        Bands.run();
        Polar.run();
        Ion.run();
        Servo.run();
        Spin.run();
        Cavity.run();
    }
}
