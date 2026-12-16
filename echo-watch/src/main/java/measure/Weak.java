package measure;

import java.nio.file.*;
import java.io.*;
import java.util.*;
import static java.lang.Math.*;
import static java.nio.charset.StandardCharsets.UTF_8;

/** Phase locked modulation of the energy of successive I/Q increments. */
public final class Weak {
    static final int K=37, DRAWS=49999;
    record Row(int n, double[] y){}
    static PrintWriter output(String name)throws IOException{return new PrintWriter("results/weak_"+name+".csv",UTF_8);}
    static List<String> lines(String name)throws IOException{
        var x=Files.readAllLines(Path.of("data/weak_"+name+".csv"));return x.subList(1,x.size());
    }
    static void analyze(String id,List<Row> rows,boolean inject,PrintWriter fft,PrintWriter summary){
        int g=rows.size(),n=rows.get(0).y.length,records=0,seed=803040+n;
        double[][] real=new double[g][K],imag=new double[g][K];
        double[] obs=new double[K],rr=new double[K],ii=new double[K];
        for(int b=0;b<g;b++){
            Row r=rows.get(b);records+=r.n;
            double[] x=r.y.clone();
            if(inject)for(int j=0;j<n;j++)x[j]*=1+.01*cos(2*PI*16*j/n);
            double avg=Arrays.stream(x).average().orElseThrow();
            for(int k=0;k<K;k++){
                double f=2*(k+4)==n?1.0/n:2.0/n;
                for(int j=0;j<n;j++){
                    double a=2*PI*(k+4)*j/n,v=f*(x[j]/avg-1)/g;
                    real[b][k]+=v*cos(a);imag[b][k]-=v*sin(a);
                }
                rr[k]+=real[b][k];ii[k]+=imag[b][k];
            }
        }
        int peak=0;
        for(int k=0;k<K;k++){
            obs[k]=hypot(rr[k],ii[k]);
            if(obs[k]>obs[peak])peak=k;
        }
        int[] point=new int[K],family=new int[K];Random random=new Random(seed);
        double[] maxes=new double[DRAWS],x=new double[K],y=new double[K];
        for(int j=0;j<DRAWS;j++){
            Arrays.fill(x,0);Arrays.fill(y,0);
            for(int b=0;b<g;b++){
                double s=random.nextBoolean()?1:-1;
                for(int k=0;k<K;k++){x[k]+=s*real[b][k];y[k]+=s*imag[b][k];}
            }
            double mx=0;
            for(int k=0;k<K;k++){
                double a=sqrt(x[k]*x[k]+y[k]*y[k]);mx=max(a,mx);if(a>=obs[k])point[k]++;
            }
            maxes[j]=mx;for(int k=0;k<K;k++)if(mx>=obs[k])family[k]++;
        }
        Arrays.sort(maxes);
        String prefix=id+","+(inject?"positive":"recorded");
        for(int k=0;k<K;k++)
            fft.printf("%s,%d,%.5f,%.12g,%.12g,%.12g,%.7f,%.7f\n",prefix,k+4,(k+4)/3.2,rr[k],ii[k],obs[k],p(point[k]),p(family[k]));
        summary.printf("%s,%d,%d,%d,%d,%.5f,%.12g,%.7f,%.7f,%.12g,%d,%d\n",prefix,g,records,n,peak+4,(peak+4)/3.2,
                obs[peak],p(point[peak]),p(family[peak]),maxes[(int)(.95*DRAWS)],seed,DRAWS);
    }
    static double p(int n){return (n+1.0)/(DRAWS+1.0);}
    static void spectrum()throws IOException{
        var groups=new LinkedHashMap<String,List<Row>>();
        for(String line:Files.readAllLines(Path.of("data/weak_steps.txt"))){
            var v=line.split(",");String key=v[0]+","+v[3]+","+v[4];
            double[] z=new double[v.length-6];
            for(int i=0;i<z.length;i++)z[i]=Double.parseDouble(v[6+i]);
            if(z.length*Integer.parseInt(v[4])!=3200)throw new IllegalArgumentException(line);
            groups.computeIfAbsent(key,t->new ArrayList<>()).add(new Row(Integer.parseInt(v[5]),z));
        }
        try(var fft=output("spectrum");var summary=output("peaks")){
            String header="source_ns,mode,step_ns,series,";
            fft.println(header+"harmonic,MHz,real,imag,amplitude,p_single,p_max37");
            summary.println(header+"groups,records,samples,harmonic,MHz,amplitude,p_single,p_max37,null_max95,seed,draws");
            for(var entry:groups.entrySet()){
                analyze(entry.getKey(),entry.getValue(),false,fft,summary);
                if(entry.getKey().contains("binned"))analyze(entry.getKey(),entry.getValue(),true,fft,summary);
            }
        }
    }
    static void predict()throws IOException{
        var groups=new TreeMap<String,List<double[]>>();
        for(String line:lines("forecast")){
            String[] v=line.split(",");
            for(String basis:new String[]{v[1],"XYZ"}){
                String k=v[0]+","+basis+","+v[3];
                groups.computeIfAbsent(k,t->new ArrayList<>()).add(new double[]{Double.parseDouble(v[5]),Double.parseDouble(v[9]),
                        Double.parseDouble(v[10]),Double.parseDouble(v[11])});
            }
        }
        try(var out=output("forecast")){
            out.println("step_ns,basis,segment,groups,test,baseline_brier,model_brier,shift_brier,gain,gain_se,relative_gain,relative_shift_gain");
            for(var e:groups.entrySet()){
                double n=0,b=0,s=0,u=0,ss=0;int g=e.getValue().size();
                for(double[] r:e.getValue()){n+=r[0];b+=r[1];s+=r[2];u+=r[3];}
                double gain=(b-s)/n;
                for(double[] r:e.getValue())ss+=pow(r[1]-r[2]-gain*r[0],2);
                out.printf("%s,%d,%.0f,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g\n",
                        e.getKey(),g,n,b/n,s/n,u/n,gain,sqrt(ss*g/(g-1))/n,(b-s)/b,(b-u)/b);
            }
        }
    }
    static void correlation()throws IOException{
        var ac=new LinkedHashMap<String,DoubleSummaryStatistics>();
        for(String line:lines("autocov")){
            String[] v=line.split(",");
            ac.computeIfAbsent(v[0]+","+v[3]+","+v[4]+","+v[5],t->new DoubleSummaryStatistics()).accept(Double.parseDouble(v[6]));
        }
        try(var out=output("memory")){
            out.println("source_ns,mode,step_ns,lag_ns,groups,mean_r,min_r,max_r");
            ac.forEach((k,s)->out.printf("%s,%d,%.10g,%.10g,%.10g\n",k,s.getCount(),s.getAverage(),s.getMin(),s.getMax()));
        }
    }
    public static void main(String[] args)throws IOException{
        Locale.setDefault(Locale.ROOT);Files.createDirectories(Path.of("results"));
        spectrum();predict();correlation();
    }
}
