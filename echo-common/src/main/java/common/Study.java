package common;

import java.nio.file.*;
import java.util.*;
import java.io.*;

public class Study {
    static final int R=19_999;

    static double[] draws(String name, double[] x, double observed) throws IOException {
        int count=0;
        for (double v:x) if(v>=observed) count++;
        Arrays.sort(x);
        try (PrintWriter out=new PrintWriter("results/"+name+"_quantiles.csv")) {
            out.println("fraction,quantile");
            for(int i=0;i<=200;i++)
                out.printf("%.3f,%.12f%n",i/200.0,x[Math.max(0,(int)Math.ceil(x.length*i/200.0)-1)]);
        }
        return new double[]{(count+1.0)/(x.length+1),x[(int)Math.ceil(.975*x.length)-1]};
    }

    public static void main(String[] args) throws Exception {
        Locale.setDefault(Locale.ROOT);
        Files.createDirectories(Path.of("results"));
        try (PrintWriter out=new PrintWriter("results/sensitivity.csv")) {
            out.println("model,amplitude,replicates,hits,fraction,expected_score,cutoff");
            Choices.run(out);
            Network.run(out);
        }
    }
}
