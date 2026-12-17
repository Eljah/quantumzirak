package turn;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Locale;

public final class Study {
    public static void main(String[] args)throws Exception{
        Locale.setDefault(Locale.ROOT);
        Files.createDirectories(Path.of("results"));
        Ion.run();
        Cone.run();
        Controls.run();
        Spin.run();
        Quartz.run();
    }
}
