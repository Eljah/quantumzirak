package power;

import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;

import static java.lang.StrictMath.*;

/** Exploratory phase-insensitive test of modulation of local I/Q noise energy. */
public final class Variance {
    private static final List<String> MODES = List.of("0.0014","0.0034","0.0055","0.0075","0.0103","0.0171");
    private static final List<String> VARIANTS = List.of("connected","raw","far","middle","injected");
    private record Row(int n,double energy,double[] lags){}
    private record Mode(String id,List<Row> tr,List<Row> te,double scale){}
    private record Stat(int n,int blocks,double power,double gap,double se,int positive,double p){}

    private static List<Mode> load(List<String> lines,String variant) {
        String source=variant.equals("far")?"connected":variant;
        List<Mode> result=new ArrayList<>();
        for(String file:MODES){
            var train=new ArrayList<Row>();var test=new ArrayList<Row>();
            double sum=0;int count=0;
            for(String line:lines) {
                if(!line.startsWith(file+","))continue;
                String[] fields=line.split(",");
                if(!fields[5].equals(source))continue;
                var data=switch(fields[1]){
                    case "train" -> train;
                    case "test" -> test;
                    default -> throw new IllegalArgumentException(line);
                };
                if(fields.length!=70||Integer.parseInt(fields[2])!=3200+200*data.size())
                    throw new IllegalArgumentException("wrong time or lag count");
                int n=Integer.parseInt(fields[3]);
                double e=Double.parseDouble(fields[4]);
                double[] lags=new double[64];
                for(int j=0;j<64;j++){
                    if(!variant.equals("far")||j>4)lags[j]=Double.parseDouble(fields[6+j]);
                }
                data.add(new Row(n,e,lags));
                if(data==train){sum+=e*n;count+=n;}
            }
            int expected=(file.equals("0.0103")||file.equals("0.0171"))?10:25;
            if(train.size()!=expected||test.size()!=expected||!(sum>0))
                throw new IllegalArgumentException("missing variance blocks");
            result.add(new Mode(file,train,test,pow(sum/count,2)));
        }
        return result;
    }

    // Symmetric sum along the upper and lower diagonals of the fourth-order array.
    private static double power(Row row,int k) {
        double s=row.lags[0];
        for(int j=1;j<64;j++)s+=2*row.lags[j]*cos(2*PI*k*j/64);
        return s;
    }
    private static double signProbability(int blocks,int positive) {
        double p=0,comb=1;
        for(int j=0;j<=blocks;j++){
            if(j>=positive)p+=comb;
            comb*=((double)(blocks-j))/(j+1);
        }
        return scalb(p,-blocks);
    }

    private static Stat stat(Mode mode,boolean heldOut,int k) {
        var rows=heldOut?mode.te:mode.tr;
        double gap=0,power=0;
        int n=0,pos=0,B=rows.size();
        double[] d=new double[B];
        for(int j=0;j<B;j++){
            var r=rows.get(j);
            double p=power(r,k);
            d[j]=(p-.5*(power(r,k-1)+power(r,k+1)))*r.n/mode.scale;
            if(d[j]>0)pos++;
            gap+=d[j];power+=p*r.n/mode.scale;n+=r.n;
        }
        gap/=n;power/=n;
        double se=0;
        for(int j=0;j<B;j++)se+=pow(d[j]-rows.get(j).n*gap,2);
        return new Stat(n,B,power,gap,sqrt(se*B/(B-1))/n,pos,signProbability(B,pos));
    }

    private static int choose(List<Mode> modes) {
        double best=Double.NEGATIVE_INFINITY;
        int winner=-1;
        for(int k=8;k<=29;k++){
            double low=Double.POSITIVE_INFINITY;
            for(var mode:modes)low=min(low,stat(mode,false,k).gap);
            if(low>best){best=low;winner=k;}
        }
        return winner;
    }

    public static void run() throws Exception {
        var lines=Files.readAllLines(Path.of("data/variance.csv"));
        if(lines.size()!=961)throw new IllegalArgumentException("unexpected variance rows");
        List<Mode> clean=load(lines,"connected"),injected=load(lines,"injected");
        int primary=choose(clean),artificial=choose(injected);
        try(var s=new PrintWriter(Files.newBufferedWriter(Path.of("results/variance_scan.csv")));
            var t=new PrintWriter(Files.newBufferedWriter(Path.of("results/variance_test.csv")))){
            s.println("variant,file,k,f_mhz,train_contrast,test_contrast,test_se");
            t.println("variant,file,k,f_mhz,n,blocks,train_contrast,test_power,test_contrast,test_se,positive,p_sign");
            for(String variant:VARIANTS){
                int candidate=variant.equals("injected")?artificial:primary;
                var modes=load(lines,variant);
                for(var mode:modes)for(int k=8;k<=29;k++){
                    var a=stat(mode,false,k);
                    var b=stat(mode,true,k);
                    double f=k*25./64.;
                    s.printf(Locale.ROOT,"%s,%s,%d,%.6f,%.12f,%.12f,%.12f%n",
                        variant,mode.id,k,f,a.gap,b.gap,b.se);
                    if(k==candidate)t.printf(Locale.ROOT,"%s,%s,%d,%.6f,%d,%d,%.12f,%.12f,%.12f,%.12f,%d,%.12f%n",
                        variant,mode.id,k,f,b.n,b.blocks,a.gap,b.power,b.gap,b.se,b.positive,b.p);
                }
            }
            if(s.checkError()||t.checkError())throw new java.io.IOException("variance output");
        }
    }
    public static void main(String[] args)throws Exception{run();}
}
