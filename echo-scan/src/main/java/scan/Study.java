package scan;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.function.DoubleUnaryOperator;
import static java.lang.StrictMath.*;

public final class Study {
    static PrintWriter out(String name,String header)throws IOException{
        var w=new PrintWriter(Files.newBufferedWriter(Path.of("results",name+".csv")));
        w.println(header);
        return w;
    }
    static List<String[]> rows(String name)throws IOException{
        return Files.readAllLines(Path.of("data",name+".csv")).stream().skip(1)
                .map(s->s.split(",",-1)).toList();
    }
    static double val(String[] a,int i){return Double.parseDouble(a[i]);}
    static double sq(double x){return x*x;}
    // Uniform coarse search, then refine the best grid neighbourhood.
    static double min1(DoubleUnaryOperator fn,double a,double b,int steps){
        double dx=(b-a)/steps,best=a,v=Double.POSITIVE_INFINITY;
        for(int i=0;i<=steps;i++){
            double x=a+i*dx,y=fn.applyAsDouble(x);
            if(y<v){best=x;v=y;}
        }
        double lo=max(a,best-dx),hi=min(b,best+dx);
        for(int i=0;i<56;i++){
            double x=(lo*2+hi)/3,y=(lo+hi*2)/3;
            if(fn.applyAsDouble(x)<fn.applyAsDouble(y))hi=y;else lo=x;
        }
        double z=(lo+hi)*.5;
        return fn.applyAsDouble(z)<v?z:best;
    }
    public static void main(String[] args)throws Exception{
        Locale.setDefault(Locale.ROOT);
        Files.createDirectories(Path.of("results"));
        Yb.run();
        Sr.run();
        Scales.run();
        Allan.run();
        Window.run();
        Pilot.run();
        Servo.run();
        System.out.println("Rebuilt scan tables");
    }
}
