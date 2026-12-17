package power;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.StrictMath.*;
import static power.Spectrum.*;

/** Held-back phase check. The separation of the two segment starts is 40 samples. */
final class Late {
    static double auto(double[] lag,int from,int len,double f){
        double s=lag[from];
        for(int d=1;d<len;d++)s+=2*lag[from+d]*cos(2*PI*.04*f*d);
        return s;
    }
    static double cross(double[] lag,double f){
        double s=0;
        for(int j=-23;j<=23;j++)s+=lag[88+23+j]*cos(2*PI*.04*f*(40+j));
        return s;
    }
    record Group(String file,String prep,int t,int n,double[] lag) {}
    static List<Group> readGroups()throws IOException{
        List<Group> list=new ArrayList<>();
        var meta=Files.readAllLines(Path.of("data/late_groups.csv"));
        try(var bin=new DataInputStream(new BufferedInputStream(Files.newInputStream(Path.of("data/late.bin"))))){
            if(bin.readInt()!=0x515a454c)throw new IOException("late magic");
            for(int i=1;i<meta.size();i++){
                String[] r=meta.get(i).split(",");
                int n=bin.readInt();
                if(n!=Integer.parseInt(r[4]))throw new IOException("late length");
                double[] lag=new double[135];
                for(int k=0;k<lag.length;k++)lag[k]=bin.readInt()*1e-9;
                list.add(new Group(r[0],r[1],Integer.parseInt(r[2]),n,lag));
            }
            if(bin.read()!=-1||list.size()!=660)throw new IOException("incomplete late data");
        }
        return list;
    }
    static Stats[] cluster(List<Group> rows,double f,int expected){
        Map<String,double[]> grouped=new TreeMap<>();
        for(var r:rows){
            double main=auto(r.lag,0,64,f);
            double background=(auto(r.lag,0,64,f-1/T)+auto(r.lag,0,64,f+1/T))*.5;
            double phase=cross(r.lag,f)/auto(r.lag,64,24,f);
            if(!(abs(phase)<1&&background>0))throw new IllegalStateException("late normalization");
            var a=grouped.computeIfAbsent(r.file+"_"+r.t,k->new double[3]);
            a[0]+=r.n;a[1]+=r.n*(main/background-1);a[2]+=r.n*phase;
        }
        if(grouped.size()!=expected)throw new IllegalStateException("late clusters");
        int[] counts=new int[expected];
        double[] contrasts=new double[expected],phases=new double[expected];
        int j=0;
        for(var a:grouped.values()){
            counts[j]=(int)a[0];contrasts[j]=a[1];phases[j]=a[2];j++;
        }
        return new Stats[]{summarize(contrasts,counts,true),summarize(phases,counts,true)};
    }
    static void run()throws Exception{
        var data=readGroups();
        try(var w=out("late","scope,f_mhz,n,contrast,contrast_se,contrast_hits,contrast_p,phase,phase_se,phase_hits,phase_p,p_joint");
            var u=out("late_modes","file,prep,f_mhz,n,contrast,contrast_se,phase,phase_se")){
            for(double f:new double[]{10.15625,10.9375,3.125,5,5.078125,9.25}){
                boolean focus=f==10.15625||f==10.9375;
                for(boolean primary:new boolean[]{true,false}){
                    var sel=data.stream().filter(x->primary==x.prep.equals("g")).toList();
                    var rows=cluster(sel,f,primary?120:50);
                    var contrast=rows[0];var phase=rows[1];
                    w.printf("%s,%.9f,%d,%.12f,%.12f,%d,%.5f,%.12f,%.12f,%d,%.5f,",
                        primary?"main":"control",f,contrast.n(),contrast.contrast(),contrast.se(),contrast.hits(),contrast.p(),
                        phase.contrast(),phase.se(),phase.hits(),phase.p());
                    if(focus&&primary)w.printf("%.5f",min(1,2*max(contrast.p(),phase.p())));
                    w.println();
                    for(var key:sel.stream().map(x->x.file+","+x.prep).distinct().toList()){
                        var part=sel.stream().filter(x->key.equals(x.file+","+x.prep)).toList();
                        var group=cluster(part,f,part.size()/3);
                        var a=group[0];var b=group[1];
                        u.printf("%s,%.9f,%d,%.12f,%.12f,%.12f,%.12f%n",key,f,a.n(),a.contrast(),a.se(),b.contrast(),b.se());
                    }
                }
            }
        }
    }
}
