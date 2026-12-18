package common;

import java.nio.file.*;
import java.util.*;
import java.io.*;

class Choices {
    record Item(int id, int n, int inject, int s, long groups, double q, long eq, long flat, double variance) {
        static Item read(String row) {
            String[] x=row.split(",");
            return new Item(Integer.parseInt(x[0]),Integer.parseInt(x[1]),Integer.parseInt(x[2]),
                    Integer.parseInt(x[3]),Long.parseLong(x[4]),Double.parseDouble(x[5]),
                    Long.parseLong(x[6]),Long.parseLong(x[7]),Double.parseDouble(x[8]));
        }
    }

    static void run(PrintWriter sensitivity) throws Exception {
        var rows = Files.readAllLines(Path.of("data/settings.csv")).stream().skip(1).map(Item::read).toList();
        var rounds = rows.stream().map(Item::id).distinct().toList();
        if (rounds.size()!=24) throw new IOException("round count");
        try (var in=new DataInputStream(new BufferedInputStream(Files.newInputStream(Path.of("data/qr_random.bin"))));
             var out=new PrintWriter("results/qr_rounds.csv");
             var shifts=new PrintWriter("results/qr_shifts.csv");
             var tests=new PrintWriter("results/qr_tests.csv")) {
            out.println("round,n,inject,trials,matched_q,all_q,delta,sd,agreement,other_agreement,constant,constant_all");
            shifts.println("n,inject,shift,q,agreement");
            tests.println("n,inject,groups,trials,delta,sd,p,q975,bonferroni_p");
            for(int mode:new int[]{16,256,4096,-256}) {
                int n=Math.abs(mode),flag=mode<0?1:0;
                var selected=rows.stream().filter(x->x.n==n && x.inject==flag).toList();
                var scopes=new LinkedHashMap<String,List<Integer>>();
                for(int id:rounds) scopes.put(""+id,List.of(id));
                scopes.put("early",rounds.subList(0,12));
                scopes.put("late",rounds.subList(12,24));
                scopes.put("all",rounds);
                for(var entry:scopes.entrySet()) {
                    String label=entry.getKey();
                    double[] q=new double[16];
                    long[] eq=new long[16];
                    long g=0,flat=0,flatAll=0;
                    double variance=0;
                    for(Item z:selected) if(entry.getValue().contains(z.id)) {
                        q[z.s]+=z.q*z.groups;
                        eq[z.s]+=z.eq;
                        flatAll+=z.flat;
                        if(z.s==0) {
                            variance+=z.variance;
                            flat+=z.flat;
                            g+=z.groups;
                        }
                    }
                    long trials=g*16*n;
                    double all=Arrays.stream(q).sum()/(16*g), matched=q[0]/g;
                    double sd=Math.sqrt(variance)/g,delta=matched-all;
                    out.printf("%s,%d,%d,%d,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%d,%d%n",
                            label,n,flag,trials,matched,all,delta,sd,eq[0]/(double)trials,
                            (Arrays.stream(eq).sum()-eq[0])/(15.0*trials),flat,flatAll);
                    if (!label.equals("all")) continue;
                    for (int s=0;s<16;s++)
                        shifts.printf("%d,%d,%d,%.12f,%.12f%n",n,flag,s,q[s]/g,eq[s]/(double)trials);
                    if (n==256) {
                        double[] x=new double[Study.R];
                        for(int i=0;i<x.length;i++) x[i]=in.readDouble()/g;
                        double[] p=Study.draws("qr"+flag,x,delta);
                        if(flag==0) Sensitivity.choices(sensitivity,x,p[1]);
                        tests.printf("%d,%d,%d,%d,%.12f,%.12f,%.5f,%.12f,%s%n",n,flag,g,trials,
                            delta,sd,p[0],p[1],flag==0?String.format("%.5f",Math.min(1,2*p[0])):"");
                    }
                }
            }
            if(in.read()!=-1) throw new IOException("extra draws");
        }
    }
}
