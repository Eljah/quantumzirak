package rotor;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;

public final class Tin {
    // Peak numbering labels consecutive lines only; it does not identify the isotropic one.
    static double[] line(List<double[]> data){
        double s=0,t=0,ss=0,st=0,n=data.size();
        for(var r:data){s+=r[0];t+=r[1];ss+=r[0]*r[0];st+=r[0]*r[1];}
        double b=(st-s*t/n)/(ss-s*s/n);
        double a=(t-b*s)/n,rss=0;
        for(var r:data)rss+=pow(r[1]-a-b*r[0],2);
        return new double[]{a,b,sqrt(rss/n)};
    }
    public static void run()throws IOException{
        var data=new TreeMap<Integer,List<double[]>>();
        for(String row:Files.readAllLines(Path.of("data/tin_pixels.csv")).stream().skip(1).toList()){
            String[] v=row.split(",");
            data.computeIfAbsent(Integer.valueOf(v[1]),k->new ArrayList<>()).add(new double[]{Double.parseDouble(v[2]),Double.parseDouble(v[3])});
        }
        double dx=line(data.remove(0))[1]/250;
        try(var out=new PrintWriter(Files.newBufferedWriter(Path.of("results/tin_comb.csv")))){
            out.println("threshold,n,pixels_ppm,pixels_step,rms_pixels,ppm_step,estimate_Hz");
            for(var e:data.entrySet()){
                double[] p=line(e.getValue());double ppm=p[1]/dx;
                out.printf(Locale.ROOT,"%d,%d,%.9f,%.9f,%.9f,%.9f,%.3f%n",e.getKey(),e.getValue().size(),dx,p[1],p[2],ppm,ppm*4*37.290632);
            }
        }
    }
}
