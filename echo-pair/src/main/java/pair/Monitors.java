package pair;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static pair.Archive.*;

/** Compare lag scores with within-file monitor ranks. No changes to the primary sample. */
final class Monitors {
    record Row(int gps,int file,double score,double h,double l) {}
    static double[] rank(double[] x) {
        double[] r=new double[x.length];
        for (int i=0;i<x.length;i++)
            for (double y:x) r[i]+=Math.signum(x[i]-y)*.5;
        return r;
    }
    static double corr(double[] x,double[] y) {
        double xx=0,yy=0,xy=0;
        for(int i=0;i<x.length;i++) {xx+=x[i]*x[i];yy+=y[i]*y[i];xy+=x[i]*y[i];}
        return xy/Math.sqrt(xx*yy);
    }
    static void compare(Archive fresh, Archive old) throws IOException {
        Map<Integer,Block> lookup=new TreeMap<>();
        for (var a:List.of(fresh,old)) for(var b:a.blocks) lookup.put(b.gps(),b);
        var data=new TreeMap<Integer,String[][]>();
        var source=Path.of("environment/monitor.csv");
        var head=Files.readAllLines(source).get(0).split(",");
        for (String line:lines(source)) {
            String[] s=line.split(",",-1);
            int gps=Integer.parseInt(s[3]);
            if(!lookup.containsKey(gps)) continue;
            if(lookup.get(gps).file()!=Integer.parseInt(s[1])) throw new IOException("monitor offset "+gps);
            var pair=data.computeIfAbsent(gps,t->new String[2][]);
            int site=List.of("H1","L1").indexOf(s[4]);
            if(pair[site]!=null) throw new IOException("Duplicate frame "+gps);
            pair[site]=s;
        }
        try (var w=Study.csv("monitors","group,channel,files,blocks,seconds,mean_rho_h,mean_rho_l,mean_joint,mean_h_l,subset_lag");
             var detail=Study.csv("monitor_files","group,channel,file_gps,blocks,rho_h,rho_l,joint,h_l,subset_lag")) {
            for(String group:List.of("april","O3_new","O4a")) {
                for (int col:new int[]{5,6,7,9}) {
                    var files=new TreeMap<Integer,List<Row>>();
                    for (var entry:data.entrySet()) {
                        var b=lookup.get(entry.getKey());
                        var tag=b.month().equals("2019-04")?"april":b.run().equals("O4a")?"O4a":"O3_new";
                        if(!tag.equals(group)) continue;
                        String[][] m=entry.getValue();
                        if(m[0]==null || m[1]==null || m[0][col].isEmpty() || m[1][col].isEmpty()) continue;
                        files.computeIfAbsent(b.file(),k->new ArrayList<>()).add(
                            new Row(b.gps(),b.file(),b.scores()[0],Double.parseDouble(m[0][col]),Double.parseDouble(m[1][col])));
                    }
                    int k=0,n=0;
                    double rh=0,rl=0,joint=0,both=0,total=0;
                    for(var rows:files.values()) {
                        if(rows.size()<4) continue;
                        var raw=rows.stream().mapToDouble(Row::score).toArray();
                        double[] y=rank(raw);
                        double[] u=rank(rows.stream().mapToDouble(Row::h).toArray());
                        double[] v=rank(rows.stream().mapToDouble(Row::l).toArray());
                        double h=corr(y,u), l=corr(y,v), hl=corr(u,v);
                        double[] pair=new double[u.length];
                        for (int i=0;i<u.length;i++) pair[i]=u[i]+v[i];
                        double common=corr(y,rank(pair));
                        if (!Double.isFinite(h+l+common)) continue;
                        double sum=Arrays.stream(raw).sum();
                        detail.println(String.join(",",group,head[col],""+rows.get(0).file(),""+rows.size(),
                            Study.num(h),Study.num(l),Study.num(common),Study.num(hl),Study.num(sum/rows.size())));
                        k++;n+=rows.size();rh+=h;rl+=l;joint+=common;both+=hl;total+=sum;
                    }
                    if (k>0) w.println(String.join(",",group,head[col],""+k,""+n,""+30*n,Study.num(rh/k),
                            Study.num(rl/k),Study.num(joint/k),Study.num(both/k),Study.num(total/n)));
                }
            }
        }
    }
}
