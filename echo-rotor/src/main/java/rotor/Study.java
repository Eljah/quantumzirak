package rotor;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Locale;

public final class Study {
    public static void main(String[] args)throws Exception{
        Locale.setDefault(Locale.ROOT);
        Files.createDirectories(Path.of("results"));
        Xenon.run();
        Fid.run();
        Mas.run();
        War.run();
        Vas.run();
        Phase.run();
        Tin.run();
    }
}
