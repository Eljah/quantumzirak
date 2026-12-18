package common;

import java.io.*;
import java.util.*;

/** Exploratory power calculations with a fixed cutoff, not confidence limits. */
class Sensitivity {
    static void choices(PrintWriter out, double[] draws, double threshold) {
        // Approximate location shift under i.i.d. signed copying at rate f.
        for (double f : new double[]{0,.001,.002,.003,.004,.005,.01}) {
            double lift=255*(15.0/16)*f*f;
            int hits=0;
            for(double d:draws) if(d+lift>=threshold) hits++;
            out.printf("CURBy_model,%.4f,%d,%d,%.8f,%.12f,%.12f%n",
                       f,draws.length,hits,hits/(double)draws.length,lift,threshold);
        }
    }

    static void network(PrintWriter out, List<Network.Block> blocks, double threshold) {
        // Relative shifts are drawn first, then add one sign per 125 ms common to H,L,V.
        // A fixed threshold is used throughout. Reuse each random design at every amplitude.
        int reps=200;
        for (double amp : new double[]{0,.005,.01,.015,.02,.025}) {
            var rng=new SplittableRandom(27003);
            int hits=0;
            double mean=0;
            double[][] x=new double[3][256];
            for(int m=0;m<reps;m++) {
                double sum=0;
                for(Network.Block k:blocks) {
                    int u=8*rng.nextInt(32),v=8*rng.nextInt(32);
                    for(int i=0;i<256;i++) {
                        double delta=rng.nextBoolean()?amp:-amp;
                        x[0][i]=k.levels()[0][0][i]+delta;
                        x[1][i]=k.levels()[1][0][(i+u)&255]+delta;
                        x[2][i]=k.levels()[2][0][(i+v)&255]+delta;
                    }
                    for (double[] series:x) Network.normalize(series);
                    for(int i=0;i<256;i++)
                        sum+=x[0][i]*x[1][i]+x[0][i]*x[2][i]+x[1][i]*x[2][i];
                }
                double z=sum/(3*blocks.size());
                mean+=z/reps;
                if(z>=threshold) hits++;
            }
            out.printf("HLV_replay,%.4f,%d,%d,%.8f,%.12f,%.12f%n",
                        amp,reps,hits,hits/(double)reps,mean,threshold);
        }
    }
}
