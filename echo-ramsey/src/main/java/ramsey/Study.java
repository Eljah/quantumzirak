package ramsey;
import java.nio.file.*;
public final class Study {
    public static void main(String[] args)throws Exception{
        Files.createDirectories(Path.of("results"));
        Pulses.run();
        Signals.run();
        Curve.run();
        Slide.run();
        Trap.run();
        Selection.run();
        Headers.run();
        Sky.run();
        Replay.run();
    }
}
