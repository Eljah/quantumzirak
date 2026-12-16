package sync;

import java.io.*;
import java.nio.file.*;
import java.security.*;
import java.util.*;
import static java.nio.charset.StandardCharsets.UTF_8;

public final class Study {
    static void require(boolean ok,String m){if(!ok)throw new IllegalArgumentException(m);}
    static void verify(Path f,String expected)throws Exception{
        var md=MessageDigest.getInstance("SHA-256");
        try(var in=new DigestInputStream(new BufferedInputStream(Files.newInputStream(f)),md)){
            in.transferTo(OutputStream.nullOutputStream());
        }
        require(HexFormat.of().formatHex(md.digest()).equals(expected),"Unexpected SHA-256 "+f);
    }
    static PrintWriter writer(String file)throws IOException{
        return new PrintWriter(Files.newBufferedWriter(Path.of(file),UTF_8));
    }
    public static void main(String[] args)throws Exception{
        Locale.setDefault(Locale.ROOT);
        Files.createDirectories(Path.of("results"));
        if(args.length>0){
            switch(args[0]){
                case "network" -> Network.prepare(Path.of(args[1]));
                case "follow" -> Follow.prepare(Path.of(args[1]));
                case "paired" -> Streams.prepare(Path.of(args[1]),Path.of(args[2]),Path.of(args[3]));
                default -> throw new IllegalArgumentException("see README.md");
            }
            return;
        }
        Network.run();
        Tables.main(args);
        Statistics.run();
        Follow.run();
    }
}
