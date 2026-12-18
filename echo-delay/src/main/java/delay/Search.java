package delay;

import java.io.*;
import java.util.*;
import java.util.stream.IntStream;
import delay.Geometry.Wave;
import delay.Archive.Epoch;

import static delay.Archive.W;
import static delay.Geometry.*;

final class Search {
    record Winner(Wave wave,double value) {}
    final List<Epoch> list;
    final int blocks;
    final String frame;
    final int columns;
    final int[] idx;
    final double[] frac;
    Search(List<Epoch> list,String frame) {
        this.list=list;
        this.blocks=Archive.count(list);
        this.frame=frame;
        columns=3*(frame.equals("earth")?1:list.size());
        idx=new int[columns*TOTAL];
        frac=new double[idx.length];
        for(int key=0;key<TOTAL;key++) {
            Wave wave=Wave.grid(frame,key);
            for(int e=0;e<columns/3;e++) {
                double[] lag=wave.samples(list.get(e).center());
                for(int p=0;p<3;p++) {
                    int col=e*3+p, row=key*columns+col;
                    int h=(int)Math.floor(lag[p]);
                    idx[row]=col*W+60+h;
                    frac[row]=lag[p]-h;
                }
            }
        }
    }

    // A single draw is shared by all candidate directions and all speeds.
    double[] scan(int mode, int draw) {
        double[] x=new double[columns*W];
        var rng=new SplittableRandom(2801000L+draw);
        for(int e=0;e<list.size();e++) {
            Epoch block=list.get(e);
            int u=draw==0?0:rng.nextInt(30), v=draw==0?0:rng.nextInt(30);
            for(int p=0;p<3;p++) {
                int shift=(p==0 ? u : p==1 ? v : (30+v-u)%30);
                int a=block.page(mode,p,shift), b=((columns==3?0:3*e)+p)*W;
                double[] values=block.data()[mode];
                for(int k=0;k<W;k++) x[b+k]+=values[a+k];
            }
        }
        double[] result=new double[TOTAL];
        for(int key=0;key<TOTAL;key++) {
            double sum=0;
            int from=key*columns, to=from+columns;
            for(int j=from;j<to;j++) {
                int i=idx[j];
                sum+=x[i]+frac[j]*(x[i+1]-x[i]);
            }
            result[key]=sum/(blocks*3);
        }
        return result;
    }
    static int best(double[] scores,int from,int to) {
        int k=from;
        for(int i=from+1;i<to;i++) if(scores[i]>scores[k]) k=i;
        return k;
    }
    Winner winner(int mode,PrintWriter speed,PrintWriter map) {
        double[] x=scan(mode,0);
        for(int b=0;b<3;b++) {
            int j=best(x,b*POINTS,(b+1)*POINTS);
            if(speed!=null) speed.printf("%s,%s,%.12f%n",Archive.CASES[mode],Wave.grid(frame,j).params(),x[j]);
        }
        if(map!=null && mode==0)
            for(int j=0;j<TOTAL;j++) map.printf("%s,%.12f%n",Wave.grid(frame,j).params(),x[j]);
        int key=best(x,0,x.length);
        return new Winner(Wave.grid(frame,key),x[key]);
    }
    double[] maxima(int reps) {
        double[] values=new double[reps];
        IntStream.range(0,reps).parallel().forEach(i->{
            double[] x=scan(0,i+1);
            values[i]=x[best(x,0,x.length)];
        });
        return values;
    }
    static double[] pairScores(List<Epoch> list,int mode,Wave wave) {
        double[] sum=new double[3];
        for(Epoch e:list) {
            double[] q=wave.samples(e.center());
            for(int p=0;p<3;p++) sum[p]+=e.at(mode,p,0,q[p]);
        }
        int n=Archive.count(list);
        for(int p=0;p<3;p++) sum[p]/=n;
        return sum;
    }
    static double average(double[] x) {return (x[0]+x[1]+x[2])/3;}
    static double[] fixedNull(List<Epoch> list,Wave wave,int reps,long seed) {
        double[] draws=new double[reps];
        int blocks=Archive.count(list);
        var rng=new SplittableRandom(seed);
        for(Epoch e:list) {
            double[] q=wave.samples(e.center());
            double[][] pair=new double[3][30];
            for(int p=0;p<3;p++)
                for(int j=0;j<30;j++) pair[p][j]=e.at(0,p,j,q[p]);
            for(int j=0;j<reps;j++) {
                int u=rng.nextInt(30),v=rng.nextInt(30);
                draws[j]+=(pair[0][u]+pair[1][v]+pair[2][(v-u+30)%30])/(3*blocks);
            }
        }
        return draws;
    }
}
