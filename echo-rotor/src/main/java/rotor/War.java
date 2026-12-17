package rotor;

import java.io.*;
import java.nio.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import static java.lang.Math.*;

/** Archival Warwick 35Cl echo data: order-by-order power, bandwidth and sensitivity checks. */
public final class War {
    static final double SW=500000;
    static double[] power(double[] data,int start,int n,double lb){
        double[] re=new double[n],im=new double[n],p=new double[n];
        for(int i=0;i<n&&i+start<data.length/2;i++){
            double f=exp(-PI*i*lb/SW);
            int j=Integer.reverse(i)>>>(32-Integer.numberOfTrailingZeros(n));
            re[j]=f*data[2*(i+start)];im[j]=f*data[2*(i+start)+1];
        }
        for(int m=2;m<=n;m*=2)for(int h=0;h<m/2;h++){
            double a=-2*PI*h/m,c=cos(a),s=sin(a);
            for(int i=h;i<n;i+=m){
                int j=i+m/2;
                double u=re[j]*c-im[j]*s,v=re[j]*s+im[j]*c;
                re[j]=re[i]-u;im[j]=im[i]-v;re[i]+=u;im[i]+=v;
            }
        }
        for(int i=0;i<n;i++)p[(i+n/2)%n]=re[i]*re[i]+im[i]*im[i];
        return p;
    }
    static double freq(int i,int n){return SW*(i-n/2)/n;}
    static double band(double[] p,double low,double high,boolean symmetric){
        double sum=0;int count=0;
        for(int i=0;i<p.length;i++){
            double f=freq(i,p.length);if(symmetric)f=abs(f);
            if(f>=low&&f<high){sum+=p[i];count++;}
        }
        return sum/count;
    }
    static PrintWriter out(String name,String header)throws IOException{
        var w=new PrintWriter(Files.newBufferedWriter(Path.of("results/war_"+name+".csv")));
        w.println(header);return w;
    }
    static void summary()throws IOException{
        var bins=new TreeMap<String,List<Double>>();
        for(String row:Files.readAllLines(Path.of("results/war_bands.csv")).stream().skip(1).toList()){
            String[] v=row.split(",");
            String key=v[1]+","+v[2]+","+v[3]+","+abs(Integer.parseInt(v[4]));
            var values=bins.computeIfAbsent(key,k->new ArrayList<>());
            if(!v[7].equals("NA"))values.add(Double.valueOf(v[7]));
        }
        try(var p=out("summary","lb_Hz,anchor,half_Hz,abs_order,available,median_ratio,max_ratio")){
            for(var e:bins.entrySet()){
                List<Double> v=e.getValue();int n=v.size();Collections.sort(v);
                if(n>0)p.printf(Locale.ROOT,"%s,%d,%.10f,%.10f%n",e.getKey(),n,(v.get(n/2)+v.get((n-1)/2))/2,v.get(n-1));
                else p.println(e.getKey()+",0,NA,NA");
            }
        }
    }
    public static void run()throws IOException{
        Files.createDirectories(Path.of("results"));
        try(var stream=new GZIPInputStream(Files.newInputStream(Path.of("data/war_fid.bin.gz")));
            var lines=out("bands","id,lb_Hz,anchor,half_Hz,order,center_Hz,margin_Hz,contrast,power_relative");
            var edge=out("edge","id,peak_Hz,noise230_240,noise240_250,noise245_250")){
            var bytes=ByteBuffer.wrap(stream.readAllBytes()).order(ByteOrder.LITTLE_ENDIAN);
            for(String row:Files.readAllLines(Path.of("data/war_acq.csv")).subList(1,6)){
                String[] a=row.split(",");int id=Integer.parseInt(a[0]),fr=Integer.parseInt(a[6]);
                double[] x=new double[2*Integer.parseInt(a[3])];
                for(int i=0;i<x.length;i++)x[i]=bytes.getDouble();
                double[] tail=power(x,2048,2048,0);
                double ref=band(tail,120000,200000,true);
                for(int lb:new int[]{0,300,1000}){
                    double[] p=power(x,Integer.parseInt(a[5]),4096,lb);
                    int imax=p.length/2;
                    for(int i=0;i<p.length;i++)if(abs(freq(i,p.length))<25000&&p[i]>p[imax])imax=i;
                    double pk=freq(imax,p.length);
                    if(lb==0)edge.printf(Locale.ROOT,"%d,%.10f,%.10f,%.10f,%.10f%n",id,pk,band(tail,230000,240000,true)/ref,band(tail,240000,250000,true)/ref,band(tail,245000,250000,true)/ref);
                    for(String anchor:new String[]{"peak","carrier"})for(int w:new int[]{3000,7000}){
                        double f=anchor.equals("peak")?pk:0;
                        double main=band(p,f-w,f+w,false);
                        for(int m=-4;m<=4;m++){
                            double u=f+m*fr,margin=SW/2-abs(u);
                            double y=band(p,u-w,u+w,false);
                            String ratio="NA",relative="NA";
                            if(margin>=w)relative=String.format(Locale.ROOT,"%.12f",y/main);
                            if(margin>=3*w){
                                double l=band(p,u-3*w,u-w,false),r=band(p,u+w,u+3*w,false);
                                ratio=String.format(Locale.ROOT,"%.10f",2*y/(l+r));
                            }
                            lines.printf(Locale.ROOT,"%d,%d,%s,%d,%d,%.10f,%.10f,%s,%s%n",id,lb,anchor,w,m,u,margin,ratio,relative);
                        }
                    }
                }
            }
            if(bytes.hasRemaining())throw new IOException("Unexpected samples");
        }
        summary();
    }
    public static void main(String[] args)throws IOException{run();}
}
