package common;

import java.util.*;
import java.io.*;
import java.nio.file.*;

class Network {
    record Block(int gps, int file, double[][][] levels) {}
    record Score(int gps, int file, double[][] r) {}
    static double median(double[] values) {
        double[] a=values.clone();
        Arrays.sort(a);
        return (a[127]+a[128])*.5;
    }

    static void normalize(double[] x) {
        double med=median(x);
        double[] d=new double[256], mean=new double[8];
        for (int i=0; i<256; i++) d[i]=Math.abs(x[i]-med);
        double limit=4*1.4826*median(d);
        for (int i=0; i<256; i++) {
            x[i]=Math.min(med+limit,Math.max(med-limit,x[i]));
            mean[i%8]+=x[i]/32;
        }
        double norm=0;
        for (int i=0; i<256; i++) {
            x[i]-=mean[i%8];
            norm+=x[i]*x[i];
        }
        if (!(norm>0)) throw new IllegalStateException("Flat time series");
        for (int i=0; i<256; i++) x[i]/=Math.sqrt(norm);
    }

    static Score score(Block block,int band,double amplitude) {
        double[][] x=new double[3][];
        for (int s=0;s<3;s++) x[s]=block.levels[s][band].clone();
        var rng=new SplittableRandom(27011L+block.gps);
        for(int i=0;i<256;i++) {
            double delta=rng.nextBoolean()?amplitude:-amplitude;
            for (double[] a:x) a[i]+=delta;
        }
        for(double[] a:x) normalize(a);
        double[][] r=new double[3][32];
        for (int s=0;s<32;s++) for (int i=0;i<256;i++) {
            int j=(i+8*s)&255;
            r[0][s]+=x[0][i]*x[1][j];
            r[1][s]+=x[0][i]*x[2][j];
            r[2][s]+=x[1][i]*x[2][j];
        }
        return new Score(block.gps,block.file,r);
    }

    static double summarize(PrintWriter out,List<Score> parts,String name,String label,int inject) throws IOException {
        int n=parts.size();
        double hl=0,hv=0,lv=0,var=0;
        for(Score k:parts) {
            hl+=k.r[0][0]/n;
            hv+=k.r[1][0]/n;
            lv+=k.r[2][0]/n;
            // U, V and (V-U) mod 32 are pairwise independent given this block.
            // The mean over all 32 shifts vanishes after within-second centering.
            for(double[] pair:k.r) for(double r:pair) var+=r*r/32;
        }
        double sd=Math.sqrt(var)/(3*n), observed=(hl+hv+lv)/3;
        out.printf("%s,%d,%s,%d,%.12f,%.12f,%.12f,%.12f,%.12f,",name,inject,label,n,hl,hv,lv,observed,sd);
        if(!label.equals("all")) {out.println(",,");return Double.NaN;}
        var shifts=new SplittableRandom(27002L);
        double[] draws=new double[Study.R];
        for(Score k:parts) for(int i=0;i<draws.length;i++) {
            int u=shifts.nextInt(32),v=shifts.nextInt(32);
            draws[i]+=(k.r[0][u]+k.r[1][v]+k.r[2][(v-u)&31])/(3*n);
        }
        double[] p=Study.draws("network_"+name+"_"+inject,draws,observed);
        out.printf("%.5f,%.12f,%s%n",p[0],p[1],name.equals("1024") && inject==0?
                String.format("%.5f",Math.min(1,2*p[0])):"");
        return p[1];
    }

    static void run(PrintWriter sensitivity) throws Exception {
        List<Block> blocks=new ArrayList<>();
        Map<Integer,String> day=new TreeMap<>();
        int count=0;
        for(String row:Files.readAllLines(Path.of("data/files.csv")).stream().skip(1).toList()) {
            String[] r=row.split(",");
            if(r[1].equals("H1")) {
                day.put(Integer.parseInt(r[0]),r[2].substring(0,10));
                count+=Integer.parseInt(r[6]);
            }
        }
        try(var in=new DataInputStream(new BufferedInputStream(Files.newInputStream(Path.of("data/levels.bin"))))) {
            for(int k=0;k<count;k++) {
                int gps=in.readInt(),base=gps-gps%4096;
                if(!day.containsKey(base) || gps%32!=0) throw new IOException("GPS "+gps);
                double[][][] v=new double[3][3][256];
                for(double[][] s:v) for(double[] b:s) for(int t=0;t<256;t++) b[t]=in.readFloat();
                blocks.add(new Block(gps,base,v));
            }
            if (in.read()!=-1) throw new IOException("trailing power samples");
        }
        try(var out=new PrintWriter("results/network.csv");
            var info=new PrintWriter("results/blocks.csv");
            var curve=new PrintWriter("results/time_shifts.csv")) {
            out.println("band,inject,scope,blocks,hl,hv,lv,mean,sd,p,q975,bonferroni_p");
            info.println("band,inject,gps,hl,hv,lv,mean");
            curve.println("band,inject,lag_s,hl,hv,lv");
            for(int mode=0;mode<4;mode++) {
                int band=mode%3;
                int inject=mode==3?1:0;
                String name=List.of("1024","256","masked").get(band);
                var parts=blocks.stream().map(b->score(b,band,inject*.02)).toList();
                for(Score k:parts) {
                    var r=k.r;
                    info.printf("%s,%d,%d,%.12f,%.12f,%.12f,%.12f%n",name,inject,k.gps,r[0][0],r[1][0],
                            r[2][0],(r[0][0]+r[1][0]+r[2][0])/3);
                }
                for(int lag=-16;lag<16;lag++) {
                    double[] y=new double[3];
                    for(Score k:parts) for(int i=0;i<3;i++) y[i]+=k.r[i][lag&31]/parts.size();
                    curve.printf("%s,%d,%d,%.12f,%.12f,%.12f%n",name,inject,lag,y[0],y[1],y[2]);
                }
                for(int gps:day.keySet())
                    summarize(out,parts.stream().filter(k->k.file==gps).toList(),name,""+gps,inject);
                for(String date:new TreeSet<>(day.values()))
                    summarize(out,parts.stream().filter(k->day.get(k.file).equals(date)).toList(),name,date,inject);
                double cutoff=summarize(out,parts,name,"all",inject);
                if(mode==0) Sensitivity.network(sensitivity,blocks,cutoff);
            }
        }
    }
}
