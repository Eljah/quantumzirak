package sync;

import java.util.*;
import java.util.zip.*;
import java.io.*;
import java.nio.file.*;
import static java.lang.Math.*;
import static sync.Study.*;

public final class Statistics {
    record Key(String source,String metric,int lag){}
    record Data(long n,long a,long b,long equal,long numerator,int width){
        double expectation(){return 1.0*numerator/width;}
        double score(){return (double)equal-expectation();}
        Data combine(Data o){
            require(width==o.width,"inconsistent width");
            return new Data(n+o.n,a+o.a,b+o.b,equal+o.equal,numerator+o.numerator,width);
        }
    }
    static Data sum(List<Data> list){return list.stream().reduce(Data::combine).orElseThrow();}
    static double excess(List<Data> rows){
        Data d=sum(rows);return d.score()/d.n;
    }
    static double clusterError(List<Data> rows,int group){
        Data all=sum(rows);double p=all.score()/all.n,ss=0;
        int groups=0;
        for(int i=0;i<rows.size();i+=group){
            Data d=sum(rows.subList(i,min(rows.size(),i+group)));
            double delta=d.score()-p*d.n;
            ss+=delta*delta;groups++;
        }
        return sqrt(ss*groups/(groups-1))/all.n;
    }
    static void run()throws Exception{
        var map=new LinkedHashMap<Key,List<Data>>();
        try(var r=new BufferedReader(new InputStreamReader(new GZIPInputStream(Files.newInputStream(Streams.CACHE)),java.nio.charset.StandardCharsets.US_ASCII))){
            r.readLine();
            for(String s;(s=r.readLine())!=null;){
                String[] v=s.split(",");
                Key key=new Key(v[0],v[3],Integer.parseInt(v[4]));
                List<Data> list=map.computeIfAbsent(key,k->new ArrayList<>());
                int group=(Integer.parseInt(v[1])-1)*32+Integer.parseInt(v[2]);
                require(list.size()==group,"observational order");
                list.add(new Data(Long.parseLong(v[6]),Long.parseLong(v[7]),Long.parseLong(v[8]),Long.parseLong(v[9]),
                        Long.parseLong(v[10]),Integer.parseInt(v[5])));
            }
        }
        require(map.size()==96,"number of streams");
        double crit=Tables.critical(.05/92);
        String columns="source,metric,lag,groups,n,a1,b1,equal,expected,rate,ref,excess_per_million,se_per_million,z,p_two,p_x92,p_x184,lo95_ppm,hi95_ppm,lo95_x92_ppm,hi95_x92_ppm,first_ppm,second_ppm,se_large_groups_ppm";
        try(var main=writer("results/paired.csv");var diagnostics=writer("results/diagnostics.csv"); var series=writer("results/series.csv");
            var model=writer("results/copy_model.csv")){
            model.println("source,unit,estimate,lo95,hi95,lo95_x92,hi95_x92,control_target,control_recovered");
            main.println(columns);diagnostics.println(columns);
            series.println("source,metric,group_start,groups,n,equal,expected,excess_per_million");
            for(var item:map.entrySet()){
                Key k=item.getKey();var rows=item.getValue();Data d=sum(rows);
                boolean eth=!k.source.equals("NIST"),check=k.source.equals("header")||k.metric.equals("injected");
                require(d.n==(eth?327680L:26114L)*d.width,"event count");
                require(rows.size()==(eth?640:103),"clusters");
                int larger=eth?32:4;
                double se=clusterError(rows,1),x=d.score()/d.n,z=x/se,p=Tables.p(z);
                if(k.lag==0&&k.metric.equals("bit")&&!check){
                    double factor=2e6*Streams.B/(Streams.B-1);
                    double increase=excess(map.get(new Key(k.source,"injected",0)))-x;
                    model.printf("%s,per_million,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f\n",
                        k.source,factor*x,factor*(x-1.96*se),factor*(x+1.96*se),factor*(x-crit*se),factor*(x+crit*se),1e6/1024,factor*increase);
                }
                String adjusted=check?",":String.format("%.10g,%.10g",min(1,92*p),min(1,184*p));
                (check?diagnostics:main).printf("%s,%s,%d,%d,%d,%d,%d,%d,%.6f,%.12f,%.12f,%.8f,%.8f,%.8f,%.10g,%s,%.8f,%.8f,%s,%.8f,%.8f,%.8f\n",
                    k.source,k.metric,k.lag,rows.size(),d.n,d.a,d.b,d.equal,d.expectation(),1.*d.equal/d.n,d.expectation()/d.n,
                    x*1e6,se*1e6,z,p,adjusted,(x-1.96*se)*1e6,(x+1.96*se)*1e6,
                    check?",":String.format("%.8f,%.8f",(x-crit*se)*1e6,(x+crit*se)*1e6),
                    excess(rows.subList(0,rows.size()/2))*1e6,excess(rows.subList(rows.size()/2,rows.size()))*1e6,clusterError(rows,larger)*1e6);
                if(k.lag==0)for(int i=0;i<rows.size();i+=larger){
                    var window=rows.subList(i,min(rows.size(),i+larger));
                    Data u=sum(window);
                    series.printf("%s,%s,%d,%d,%d,%d,%.6f,%.8f\n",k.source,k.metric,i,window.size(),u.n,u.equal,u.expectation(),1e6*u.score()/u.n);
                }
            }
        }
    }
}
