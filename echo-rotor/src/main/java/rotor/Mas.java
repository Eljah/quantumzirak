package rotor;

import java.util.*;
import java.io.*;
import java.util.zip.GZIPInputStream;
import java.nio.file.*;
import static java.lang.Math.*;

public final class Mas {
    private record Key(int speed,String scale,int width,int order){}
    private record Result(int n,int positive,double mean,double background,int rank){}
    private static PrintWriter file(String name,String header)throws IOException{
        var out=new PrintWriter(Files.newBufferedWriter(Path.of("results/mas_"+name+".csv")));
        out.println(header);return out;
    }
    private static Result summarize(List<double[]> rows){
        int n=rows.size(),pos=0;
        double[] avg=new double[41];
        for(var r:rows){
            for(int j=0;j<avg.length;j++)avg[j]+=r[j]/n;
            if(r[20]>0)pos++;
        }
        int rank=1;
        double maxBg=0;
        for(int j=0;j<avg.length;j++)if(j!=20){
            maxBg=max(maxBg,abs(avg[j]));
            if(abs(avg[j])>=abs(avg[20]))rank++;
        }
        return new Result(n,pos,avg[20],maxBg,rank);
    }
    public static void run()throws IOException{
        Files.createDirectories(Path.of("results"));
        var freqs=new TreeMap<Integer,Double>();
        try(var out=file("pair","kHz,center_ppm,minus2_delta_Hz,plus2_delta_Hz,pair_Hz,pair_minus_nominal_Hz")){
            for(var line:Files.readAllLines(Path.of("data/mas_peaks.csv")).stream().skip(1).toList()){
                String[] a=line.split(",");
                int v=Integer.parseInt(a[0]);
                double c=Double.parseDouble(a[2]),l=Double.parseDouble(a[3]),r=Double.parseDouble(a[4]);
                double f=(r-l)*500.87/4;
                freqs.put(v,f);
                out.printf(Locale.ROOT,"%d,%.8f,%.10f,%.10f,%.10f,%.10f%n",v,c,(l-c)*500.87+2000*v,(r-c)*500.87-2000*v,f,f-1000*v);
            }
        }
        Map<Key,double[]> data=new LinkedHashMap<>();
        try(var rd=new BufferedReader(new InputStreamReader(new GZIPInputStream(Files.newInputStream(Path.of("data/mas_windows.csv.gz"))),java.nio.charset.StandardCharsets.US_ASCII))){
            rd.readLine();
            String line;
            while((line=rd.readLine())!=null){
                var a=line.split(",");
                Key k=new Key(Integer.parseInt(a[0]),a[1],Integer.parseInt(a[2]),Integer.parseInt(a[3]));
                double[] values=data.computeIfAbsent(k,w->new double[41]);
                int j=20+Integer.parseInt(a[4])/40;
                values[j]=Double.parseDouble(a[6])-(Double.parseDouble(a[5])+Double.parseDouble(a[7]))*.5;
            }
        }
        if(data.size()!=7*2*3*7 || freqs.size()!=7)throw new IOException("Missing MAS rows");
        try(var detail=file("scan","kHz,scale,h_Hz,order,position_Hz,contrast_per_million,max_control_abs,rank_abs");
            var summary=file("summary","scale,h_Hz,order,omit_kHz,count,positive,mean_per_million,max_control_abs,rank_abs")){
            Map<Key,double[]> norm=new LinkedHashMap<>();
            for(var e:data.entrySet()){
                var k=e.getKey();
                if(k.order==0)continue;
                double main=data.get(new Key(k.speed,k.scale,k.width,0))[20];
                if(!(main>0))throw new IOException("Non-positive central line");
                double[] vector=Arrays.stream(e.getValue()).map(z->1e6*z/main).toArray();
                norm.put(k,vector);
                Result r=summarize(List.of(vector));
                double f=k.scale.equals("pair")?freqs.get(k.speed):1000.*k.speed;
                detail.printf(Locale.ROOT,"%d,%s,%d,%d,%.9f,%.9f,%.9f,%d%n",k.speed,k.scale,k.width,k.order,k.order*f,r.mean,r.background,r.rank);
            }
            var omissions=new ArrayList<>(freqs.keySet());omissions.add(0,0);
            for(String scale:List.of("nominal","pair"))for(int h:new int[]{2,4,8})for(int m:new int[]{2,3,4})for(int omit:omissions){
                List<double[]> rows=new ArrayList<>();
                for(var e:norm.entrySet()){
                    Key k=e.getKey();
                    if(k.scale.equals(scale)&&k.width==h&&abs(k.order)==m&&k.speed!=omit)rows.add(e.getValue());
                }
                Result r=summarize(rows);
                summary.printf(Locale.ROOT,"%s,%d,%d,%d,%d,%d,%.9f,%.9f,%d%n",scale,h,m,omit,r.n,r.positive,r.mean,r.background,r.rank);
            }
        }
    }
    public static void main(String[] args)throws IOException{run();}
}
