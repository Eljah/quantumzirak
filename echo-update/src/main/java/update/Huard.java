package update;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.StrictMath.*;

/** Test endpoint quantization against conditionally averaged final tomography.
 * Input coordinates and bars are on [-1,1], RMSE is in probability percentage points.
 */
public final class Huard {
    private record Bin(String group,int j,double x,double width,double y,double bar) {}
    private record Line(double a,double b) { double at(double x){return a+b*x;} }
    private record Score(double rmse,int n) {}
    private static final String[] MODES={"bars","pairs","equal"};
    private static final int[] BITS={0,2,3,4,5,6,7,8,9,10};

    // Integral of nearest integer rounding from 0 to x.
    private static double primitive(double x){
        double k=floor(x+.5);
        return k*(x-.5*k);
    }
    private static double predict(Bin r,int bits){
        if(bits==0)return r.x;
        int div=1<<bits;
        double a=(r.x+1-.5*r.width)*div/2, b=(r.x+1+.5*r.width)*div/2;
        return 2*(primitive(b)-primitive(a))/((b-a)*div)-1;
    }
    private static double w(Bin r,String mode){return mode.equals("equal")?1:1/(r.bar*r.bar);}
    private static int fold(Bin r,String mode){return (mode.equals("pairs")?r.j/2:r.j)%5;}
    private static Line line(List<Bin> a,int bits,String mode,int f){
        double sw=0,sx=0,sy=0,v=0,c=0;
        for(var r:a)if(fold(r,mode)!=f){
            double x=predict(r,bits),weight=w(r,mode);
            sw+=weight;sx+=weight*x;sy+=weight*r.y;
        }
        double mx=sx/sw,my=sy/sw;
        for(var r:a)if(fold(r,mode)!=f){
            double x=predict(r,bits)-mx,weight=w(r,mode);
            v+=weight*x*x;c+=weight*x*(r.y-my);
        }
        if(v/sw<1e-20) return new Line(my,0);
        return new Line(my-c/v*mx,c/v);
    }
    private static double sq(double v){return v*v;}
    private static Score cv(List<Bin> a,int bits,String mode,PrintWriter out){
        double err=0,sw=0;
        for(int f=0;f<5;f++){
            var fit=line(a,bits,mode,f);
            for(var r:a)if(fold(r,mode)==f){
                double v=predict(r,bits),y=fit.at(v);
                err+=w(r,mode)*sq(r.y-y);sw+=w(r,mode);
                if(mode.equals("bars"))out.printf(Locale.ROOT,"%s,%d,%d,%d,%.10f,%.10f%n",r.group,r.j,bits,f,v,y);
            }
        }
        return new Score(50*sqrt(err/sw),a.size());
    }

    // Lower bound allowing different post-quantization means for every occupied plateau.
    // Give boundary bins arbitrary predictions at zero cost.
    private static void bound(List<Bin> a,int bits,PrintWriter out){
        int d=1<<bits,n=0;
        var means=new HashMap<Integer,List<Bin>>();
        var smooth=line(a,0,"bars",-1);
        double sw=0,err=0,base=0;
        for(var r:a){
            double weight=w(r,"bars");
            sw+=weight;
            base+=weight*sq(r.y-smooth.at(r.x));
            double lo=(r.x+1-.5*r.width)*d/2, hi=(r.x+1+.5*r.width)*d/2;
            int q=(int)floor((lo+hi)/2+.5);
            if(lo>q-.5+1e-10&&hi<q+.5-1e-10)means.computeIfAbsent(q,k->new ArrayList<>()).add(r);
        }
        int nGroups=0;
        for(var list:means.values())if(list.size()>1){
            nGroups++;n+=list.size();
            double wy=0,wn=0;
            for(var r:list){wy+=w(r,"bars")*r.y;wn+=w(r,"bars");}
            for(var r:list)err+=w(r,"bars")*sq(r.y-wy/wn);
        }
        out.printf(Locale.ROOT,"%s,%d,%d,%d,%d,%.10f,%.10f%n",a.get(0).group,bits,a.size(),n,nGroups,
                50*sqrt(err/sw),50*sqrt(base/sw));
    }

    public static void run() throws Exception {
        Map<String,List<Bin>> groups=new LinkedHashMap<>();
        List<String> rows=Files.readAllLines(Path.of("data/huard.csv"));
        for(String row:rows.subList(1,rows.size())){
            String[] r=row.split(",",-1);
            if(r[8].isEmpty())continue;
            String key=r[0]+"_"+r[1];
            groups.computeIfAbsent(key,k->new ArrayList<>()).add(new Bin(key,Integer.parseInt(r[2]),
                       Double.parseDouble(r[4]),Double.parseDouble(r[5]),Double.parseDouble(r[7]),Double.parseDouble(r[8])));
        }
        if(rows.size()!=369||groups.size()!=9||groups.values().stream().mapToInt(List::size).sum()!=349)
            throw new IOException("Unsupported data/huard.csv");
        Files.createDirectories(Path.of("results"));
        try(var detail=new PrintWriter("results/huard_predictions.csv");
            var scores=new PrintWriter("results/huard_cv.csv");
            var bounds=new PrintWriter("results/huard_bounds.csv")){
            detail.println("curve,bin,bits,fold,quantized_mean,heldout_prediction");
            scores.println("mode,curve,bits,step_probability,n,rmse_pp");
            bounds.println("curve,bits,n,n_tied,n_groups,lower_rmse_pp,smooth_training_rmse_pp");
            for(var a:groups.values())for(int b:BITS)if(b!=0)bound(a,b,bounds);
            for(String mode:MODES)for(int b:BITS){
                double sum=0;int n=0;
                for(var e:groups.entrySet()){
                    Score score=cv(e.getValue(),b,mode,detail);
                    n+=score.n;sum+=sq(score.rmse);
                    scores.printf(Locale.ROOT,"%s,%s,%d,%.12f,%d,%.10f%n",mode,e.getKey(),b,b==0?0:1./(1<<b),score.n,score.rmse);
                }
                scores.printf(Locale.ROOT,"%s,all,%d,%.12f,%d,%.10f%n",mode,b,b==0?0:1./(1<<b),n,sqrt(sum/groups.size()));
            }
        }
    }
}
