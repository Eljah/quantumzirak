package scramble;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import static java.lang.Math.*;
import static java.nio.charset.StandardCharsets.UTF_8;

/** Squared Pauli paths on the actual back half of the mirror. */
public final class Paths {
    static final int REPS=256;
    static void check(boolean ok){if(!ok)throw new IllegalArgumentException("H2 layout");}
    static List<String> read(String file)throws IOException{
        List<String> l=Files.readAllLines(Path.of(file));return l.subList(1,l.size());
    }
    static PrintWriter out(String f)throws IOException{return new PrintWriter("results/path_"+f+".csv",UTF_8);}
    // Code I=0, X=1, Z=2, Y=3. A rotation around (cos phi, sin phi, 0).
    // For each input save P(X), P(X)+P(Z). Columns are inputs.
    static double rotation(double th,double ph,double[] p,int idx){
        double x=cos(PI*ph),y=sin(PI*ph),c=cos(PI*th),s=sin(PI*th),q=1-c;
        double[][] r={{c+x*x*q,s*y,x*y*q},{-s*y,c,s*x},{x*y*q,-s*x,c+y*y*q}};
        double sum=1;
        for(int j=0;j<3;j++){
            double a=r[0][j]*r[0][j],b=r[1][j]*r[1][j],d=r[2][j]*r[2][j];
            check(abs(a+b+d-1)<1e-12);
            p[idx+2*j]=a;p[idx+2*j+1]=a+b;
            sum+=a*a+b*b+d*d;
        }
        return -log(sum/4)/log(2);
    }
    record Estimate(double weight,double flips,double success){}
    static Estimate calc(int n,int layers,long[] partner,double[] p,long seed,int reps){
        var rng=new SplittableRandom(seed);
        long weight=0;
        double wrong=0,success=0;
        for(int site=0;site<n;site++)for(int axis=1;axis<=3;axis++)for(int trial=0;trial<reps;trial++){
            long x=(axis&1)==0?0:1L<<site,z=(axis&2)==0?0:1L<<site;
            for(int l=0;l<layers;l++){
                // RZZ(pi/2): every X or Y toggles Z at both endpoints.
                for(long m=x;m!=0;m&=m-1)z^=partner[l*n+Long.numberOfTrailingZeros(m)];
                long xx=0,zz=0;double ok=1;
                if(l==layers-1)weight+=Long.bitCount(x|z);
                for(long m=x|z;m!=0;m&=m-1){
                    int j=Long.numberOfTrailingZeros(m);
                    long bit=1L<<j;
                    int k=6*(l*n+j)+(((x&bit)!=0?1:0)+((z&bit)!=0?2:0)-1)*2;
                    if(l==layers-1){wrong+=1-(p[k+1]-p[k]);ok*=p[k+1]-p[k];}
                    else{
                        double a=rng.nextDouble();
                        if(a<p[k]||a>=p[k+1])xx|=bit;
                        if(a>=p[k])zz|=bit;
                    }
                }
                if(l==layers-1)success+=ok;
                z=zz;x=xx;
            }
        }
        double total=n*3.*reps;
        return new Estimate(weight/total,wrong/total,success/total);
    }
    static final class Circuit {
        String series,prefix,key;
        int n,d,id,shots,bad,errors;
        double[] polar,p;
        int[] edge;
        long[] partner;
        int[] hit;
        double cost,magic;
        Estimate a,b;
        Circuit(String[] v,DataInputStream in,double cost,String[] start)throws IOException{
            this.cost=cost;series=v[0];n=Integer.parseInt(v[1]);d=Integer.parseInt(v[2]);id=Integer.parseInt(v[3]);
            prefix=series+","+n+","+d+","+id;
            key=n+","+d+","+id;
            check(in.readInt()==id);
            polar=new double[n];
            for(int j=0;j<n;j++)polar[j]=pow(sin(PI*in.readDouble()),2);
            partner=new long[n*d/2];int[] links=new int[partner.length];
            for(int i=0;i<links.length;i++){
                int t=links[i]=in.readUnsignedByte();
                check(t<n&&t!=i%n);partner[i]=(1L<<t)|(1L<<(i%n));
            }
            for(int i=0;i<links.length;i++)check(links[i/n*n+links[i]]==i%n);
            edge=Arrays.copyOfRange(links,links.length-n,links.length);hit=new int[n];
            p=new double[6*partner.length];
            for(int k=0;k<partner.length;k++)magic+=rotation(in.readDouble(),in.readDouble(),p,6*k);
            double initial=0;
            String[] values=start[5].split(" ");
            check(values.length==2*n);
            double[] temp=new double[6];
            for(int j=0;j<n;j++)initial+=rotation(Double.parseDouble(values[2*j]),Double.parseDouble(values[2*j+1]),temp,0);
            check(abs(initial-Double.parseDouble(start[4]))<1e-10);
            magic=(initial+magic)/(partner.length+n);
            for(String item:v[4].split(" ")){
                long m=Long.parseLong(item,16);shots++;
                check(m>>>n==0);
                if(m!=0)bad++;
                errors+=Long.bitCount(m);
                if(Long.bitCount(m)==2){
                    int j=Long.numberOfTrailingZeros(m);
                    if((m&(1L<<edge[j]))!=0)hit[j]++;
                }
            }
        }
        void run(){
            long seed=1000003L*n+20011L*d+73L*id+series.hashCode();
            a=calc(n,d/2,partner,p,seed,REPS);
            b=calc(n,d/2,partner,p,seed+9839137L,REPS);
        }
        double weight(){return (a.weight+b.weight)*.5;}
        boolean extra(){return series.startsWith("N_scan")&&n==40;}
        void write(PrintWriter out,PrintWriter pairs){
            out.printf("%s,%d,%d,%d,%.9f,%.9f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%d\n",
                prefix,shots,bad,errors,(double)bad/shots,(double)errors/(n*shots),weight(),a.weight,b.weight,
                (a.flips+b.flips)/2,(a.success+b.success)/2,magic,3*2*REPS*n);
            for(int j=0;j<n;j++)if(j<edge[j])
                pairs.printf("%s,%d,%d,%.10f,%.10f,%.10f,%d\n",prefix,j,edge[j],polar[j],polar[edge[j]],polar[j]*polar[edge[j]],hit[j]);
        }
    }
    static List<Circuit> load()throws IOException{
        Map<String,String[]> first=new HashMap<>();
        for(String s:read("data/path_first.csv")){
            var v=s.split(",");first.put(v[0]+","+v[1]+","+v[2]+","+v[3],v);
        }
        Map<String,Double> costs=new HashMap<>();
        for(String s:read("data/cost.csv")){
            var v=s.split(",");costs.put(v[1]+","+v[2]+","+v[3],Double.parseDouble(v[8]));
        }
        var grouped=new TreeMap<String,List<String[]>>();
        for(String s:read("data/masks.csv")){
            var v=s.split(",");
            if(v[0].startsWith("N_scan")&&v[1].equals("56"))continue;
            grouped.computeIfAbsent(v[0]+"_"+v[1]+"_"+v[2],k->new ArrayList<>()).add(v);
        }
        List<Circuit> list=new ArrayList<>();
        for(var e:grouped.entrySet()){
            var file=Path.of("data/path_"+e.getKey()+".bin.gz");
            try(var in=new DataInputStream(new BufferedInputStream(new GZIPInputStream(Files.newInputStream(file))))){
                check(e.getValue().size()==50);
                for(var v:e.getValue()){
                    String key=v[1]+","+v[2]+","+v[3];
                    list.add(new Circuit(v,in,costs.get(key),first.get(v[0]+","+key)));
                }
                check(in.read()==-1);
            }
        }
        check(list.size()==1000&&list.stream().mapToInt(c->c.shots).sum()==24000);
        return list;
    }
    public static void main(String[] args)throws Exception{
        Locale.setDefault(Locale.ROOT);Files.createDirectories(Path.of("results"));
        var cs=load();
        cs.parallelStream().forEach(Circuit::run);
        try(var out=out("scores");var pairs=out("pairs")){
            out.println("series,n,d,id,shots,bad,errors,bad_rate,wrong_rate,weight,weight_A,weight_B,flips,success,mixing,paths");
            pairs.println("series,n,d,id,first,second,sin2_first,sin2_second,tangle,pair_hits");
            for(var c:cs)c.write(out,pairs);
        }
    }
}
