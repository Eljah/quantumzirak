package power;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.StrictMath.*;

/** Every lag is a sum over valid time pairs divided by the full window energy.
 * lag I->Q(d) multiplies I[t] by Q[t+d]. Input contains both signs.
 */
final class Spectrum {
    static final int LEN=64;
    static final double T=2.56;
    static final List<String> SEARCH=List.of("0.0014","0.0103","0.0171");
    record Key(String file,String prep,String split){
        boolean training(){return split.equals("pick");}
        boolean primary(){return prep.equals("g");}
        boolean selects(){return training()&&primary()&&SEARCH.contains(file);}
    }
    record Row(int t,int n,int total,double energy,double linear,double quad,double[] lag){}
    record Value(double i,double q,double re,double im,double hann) {
        double power(){return i+q;}
    }
    static Map<Key,List<Row>> read()throws IOException{
        var m=new LinkedHashMap<Key,List<Row>>();
        var rows=Files.readAllLines(Path.of("data/records.csv"));
        try(var d=new DataInputStream(new BufferedInputStream(Files.newInputStream(Path.of("data/lags.bin"))))){
            if(d.readInt()!=0x515a3236)throw new IOException("wrong lag version");
            for(int i=1;i<rows.size();i++){
                var x=rows.get(i).split(",");
                Key k=new Key(x[0],x[1],x[4]);
                var list=m.computeIfAbsent(k,ignored->new ArrayList<>());
                int t=Integer.parseInt(x[3]),n=Integer.parseInt(x[5]),count=Integer.parseInt(x[6]);
                if(n!=d.readInt()||t!=3200+200*(list.size()/3)||!"XYZ".substring(list.size()%3,list.size()%3+1).equals(x[2]))throw new IOException("misalignment");
                if(n!=(k.training()?count/3:2*count/3-count/3))throw new IOException("split error");
                double e=d.readDouble(),lin=d.readDouble(),quad=d.readDouble();
                double[] a=new double[319];
                for(int j=0;j<a.length;j++)a[j]=d.readInt()*1e-9;
                if(abs(a[0]+a[64]-1)>1.1e-9||!(e>0))throw new IOException("energy");
                list.add(new Row(t,n,count,e,lin,quad,a));
            }
            if(d.read()!=-1||m.size()!=20||rows.size()!=1321)throw new IOException("incomplete data");
        }
        return m;
    }
    static Value value(Row r,double f){
        double[] a=r.lag;
        double i=a[0],q=a[64],re=a[128],im=0,h=a[255];
        for(int d=1;d<64;d++){
            double ang=2*PI*f*.04*d,c=cos(ang);
            i+=2*c*a[d];q+=2*c*a[64+d];h+=2*c*a[255+d];
            re+=c*(a[128+d]+a[191+d]);
            im+=sin(ang)*(a[128+d]-a[191+d]);
        }
        return new Value(i,q,re,im,h);
    }
    record Stats(int n,double contrast,double se,int hits,double p,double[] parts,int[] counts){}
    interface Measure{ double at(Row r); }
    static Stats stats(List<Row> rows,Measure fn,boolean test){
        int k=rows.size()/3;
        double[] d=new double[k];int[] counts=new int[k];
        for(int j=0;j<rows.size();j++){
            var r=rows.get(j);
            int idx=j/3;
            counts[idx]+=r.n;
            d[idx]+=r.n*fn.at(r);
        }
        return summarize(d,counts,test);
    }
    static Stats summarize(double[] d,int[] counts,boolean test){
        int k=counts.length,n=Arrays.stream(counts).sum();
        double sum=0;
        for(double v:d)sum+=v;
        double avg=sum/n,s=0;
        for(int j=0;j<k;j++)s+=pow(d[j]-avg*counts[j],2);
        int hits=0;
        if(test){
            Random rand=new Random(260172);
            for(int b=0;b<19999;b++){
                double u=0;
                for(double x:d)u+=rand.nextBoolean()?x:-x;
                if(u>=sum-1e-10)hits++;
            }
        }
        return new Stats(n,avg,sqrt(k*s/(k-1))/n,hits,(hits+1.)/20000,d,counts);
    }
    static final class Fourier {
        final Map<Row,Value[]> table=new IdentityHashMap<>();
        Fourier(Map<Key,List<Row>> m){
            for(var list:m.values())for(var r:list){
                var a=new Value[33];
                for(int k=0;k<33;k++)a[k]=value(r,k/T);
                table.put(r,a);
            }
        }
        double power(Row r,int k,double amplitude){
            return table.get(r)[k].power()+(k==16?amplitude*(r.linear+amplitude*r.quad):0);
        }
        Stats profile(List<Row> rows,int k,double amplitude,boolean test){
            return stats(rows,r->2*power(r,k,amplitude)/(power(r,k-1,amplitude)+power(r,k+1,amplitude))-1,test);
        }
        int pick(Map<Key,List<Row>> m,double amplitude){
            int idx=-1;double best=Double.NEGATIVE_INFINITY;
            for(int k=8;k<=29;k++){
                int count=0;double minimum=Double.POSITIVE_INFINITY;
                for(var e:m.entrySet())if(e.getKey().selects()){
                    minimum=min(minimum,profile(e.getValue(),k,amplitude,false).contrast);count++;
                }
                if(count!=3)throw new IllegalStateException("discovery");
                if(minimum>best){best=minimum;idx=k;}
            }
            return idx;
        }
    }
    static PrintWriter out(String name,String header)throws IOException{
        PrintWriter w=new PrintWriter(Files.newBufferedWriter(Path.of("results/"+name+".csv")));
        w.println(header);return w;
    }
    static void run()throws Exception{
        var m=read();var ft=new Fourier(m);
        int chosen=ft.pick(m,0);
        System.out.println("Candidate k="+chosen+", MHz="+(chosen/T));
        try(var power=out("power","file,prep,split,k,f_mhz,n,contrast,se");
            var test=out("candidate","file,prep,k,n,contrast,se,hits,p");
            var blocks=out("blocks","file,prep,t_ns,n,contrast")){
            for(var e:m.entrySet()){
                var key=e.getKey();var rows=e.getValue();
                for(int k=8;k<=29;k++){
                    boolean check=k==chosen&&!key.training();
                    Stats s=ft.profile(rows,k,0,check);
                    power.printf("%s,%s,%s,%d,%.9f,%d,%.12f,%.12f%n",key.file,key.prep,key.split,k,k/T,s.n,s.contrast,s.se);
                    if(check){
                        test.printf("%s,%s,%d,%d,%.12f,%.12f,%d,%.5f%n",key.file,key.prep,k,s.n,s.contrast,s.se,s.hits,s.p);
                        for(int j=0;j<s.counts.length;j++){
                            blocks.printf("%s,%s,%d,%d,%.12f%n",key.file,key.prep,rows.get(j*3).t,s.counts[j],s.parts[j]/s.counts[j]);
                        }
                    }
                }
            }
        }
        Diagnostics.run(m,ft,chosen);
    }
}
