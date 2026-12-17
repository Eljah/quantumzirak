package update;

import java.nio.file.*;
import java.util.*;
import static update.Qnl.*;
import static java.lang.StrictMath.*;

/** Exploratory transfer of a training-only oscillation frequency into the bit predictor. */
final class Frequency {
    static double[][] harmonics(double f,int blockPhase){
        var rows=new ArrayList<double[]>();
        if(blockPhase>=0)rows.addAll(Arrays.asList(models().get(14+blockPhase).basis()));
        for(int h=0;h<2;h++){
            double[] dc=new double[P],s=new double[P],c=new double[P];
            for(int t=0;t<32;t++){
                double phi=2*PI*f*.040*t;
                dc[32*h+t]=1;
                s[32*h+t]=sin(phi);
                c[32*h+t]=cos(phi);
            }
            if(blockPhase<0)rows.add(dc);
            rows.add(s);
            rows.add(c);
        }
        return rows.toArray(double[][]::new);
    }
    static double sse(List<Pool> pools,String file,double[][] z,boolean train) {
        double s=0;
        for(var p:pools)if(p.file().equals(file)||file.equals("both")&&!p.file().equals("slow")){
            var g=p.train();
            s+=loss(train?g.a():g.b(),weights(g.a(),z,64),64);
        }
        return s;
    }
    static void run()throws Exception{
        var pools=data();
        var freq=new HashMap<String,Double>();
        for(var r:Files.readAllLines(Path.of("results/rabi_fit.csv"))){
            String[] x=r.split(",");
            if(x[1].equals("final"))freq.put(x[0],Double.parseDouble(x[6]));
        }
        try(var w=out("frequency","file,source,f_mhz,block_offset_ns,parameters,n_train,n_test,train_mse,test_mse")){
            for(int off=-1;off<8;off++){
                double best=Double.POSITIVE_INFINITY,f=0;
                for(int i=1;i<=100;i++){
                    double q=sse(pools,"both",harmonics(i*.05,off),true);
                    if(q<best){best=q;f=i*.05;}
                }
                for(String file:List.of("middle","fast")){
                    int a=0,b=0;
                    for(var p:pools)if(p.file().equals(file)){a+=p.train().train();b+=p.train().test();}
                    for(String source:List.of("own","swapped","shared")){
                        double u=switch(source){
                            case "own" -> freq.get(file);
                            case "swapped" -> freq.get(file.equals("middle")?"fast":"middle");
                            default -> f;
                        };
                        var z=harmonics(u,off);
                        w.printf(Locale.ROOT,"%s,%s,%.8f,%d,%d,%d,%d,%.12f,%.12f%n",file,source,u,off<0?-1:40*off,z.length,a,b,
                                sse(pools,file,z,true)/a,sse(pools,file,z,false)/b);
                    }
                }
            }
        }
    }
}
