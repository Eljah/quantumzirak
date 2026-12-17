package axis;
import java.nio.file.*;
public final class Study {
    public static void main(String[] args) throws Exception {
        Files.createDirectories(Path.of("results"));
        Frf.run();
        Cone.run();
        Heading.run();
        Cesium.run();
        Spin.run();
    }
}
