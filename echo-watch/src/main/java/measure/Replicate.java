package measure;

import java.nio.file.*;
import java.io.*;
import java.util.*;
import static java.lang.Math.*;
import static java.nio.charset.StandardCharsets.UTF_8;

/** Follow-up fixed in FOLLOWUP.md. No frequency scan on the replication sample. */
public final class Replicate {
    record Tone(String axis,int duration,int n,double x,double y){}
    static List<Tone> read(String file,String mode,int step)throws IOException{
        List<Tone> list=new ArrayList<>();
        Set<String> seen=new HashSet<>();
        for(String line:Files.readAllLines(Path.of("data/"+file+"_steps.txt"))){
            String[] v=line.split(",");
            if(!v[3].equals(mode)||Integer.parseInt(v[4])!=step)continue;
            int w=v.length-6,t=Integer.parseInt(v[2]),n=Integer.parseInt(v[5]);
            if(w*step!=3200||!v[1].matches("[XYZ]")||t<4400||t>5000||t%100!=0||n<=0||!seen.add(v[1]+t))
                throw new IOException("unexpected group "+file);
            double[] d=new double[w];
            for(int j=0;j<w;j++)d[j]=Double.parseDouble(v[j+6]);
            double avg=Arrays.stream(d).average().orElseThrow(),x=0,y=0;
            for(int j=0;j<w;j++){
                double a=2*PI*36*j/w,u=2.0/w*(d[j]/avg-1);
                x+=u*cos(a);y-=u*sin(a);
            }
            if(!Double.isFinite(x+y))throw new IOException("invalid data");
            list.add(new Tone(v[1],t,n,x,y));
        }
        if(list.size()!=21)throw new IOException("need all 21 groups");
        return list;
    }
    static double[] write(String label,List<Tone> rows,String axes,double[] ref,PrintWriter out){
        Tone[] use=rows.stream().filter(r->axes.contains(r.axis)).toArray(Tone[]::new);
        int m=use.length,records=0,comb=1<<(m-1),ge=0;
        double x=0,y=0;
        for(Tone a:use){x+=a.x;y+=a.y;records+=a.n;}
        double observed=hypot(x,y);
        // Joint sign reversal leaves the modulus unchanged. Enumerate one from each pair.
        for(int mask=0;mask<comb;mask++){
            double u=use[0].x,v=use[0].y;
            for(int j=1;j<m;j++){
                int sign=(mask&(1<<(j-1)))==0?1:-1;
                u+=sign*use[j].x;v+=sign*use[j].y;
            }
            if(hypot(u,v)>=observed-1e-14)ge++;
        }
        double align=ref==null?1:(x*ref[0]+y*ref[1])/(observed*hypot(ref[0],ref[1]));
        out.printf("%s,%s,%d,%d,%.12g,%.12g,%.12g,%.7f,%.9f,%d,%d,%.12g\n",
            label,axes,m,records,x/m,y/m,observed/m,toDegrees(atan2(y,x)),align,ge,comb,(double)ge/comb);
        return new double[]{x,y};
    }
    /** Diagnostic on a fixed direction learned from the first data set, using new groups only. */
    static void sensitivity(List<Tone> rows,double[] ref)throws IOException{
        int g=rows.size(),num=1<<(g-1),ge=0;
        double a=hypot(ref[0],ref[1]),mean=0,x=0,y=0;
        double[] proj=new double[g],lo=new double[num-1],hi=new double[num-1];
        for(int j=0;j<g;j++){
            Tone r=rows.get(j);
            mean+=proj[j]=(r.x*ref[0]+r.y*ref[1])/a;
            x+=r.x-ref[0]/g;y+=r.y-ref[1]/g;
        }
        // For scalar shift b and two complementary sums of residuals A and B,
        // |A-B| >= |A+B| iff AB <= 0. Nontrivial partitions contribute an
        // interval between their subset means. All contain the observed mean.
        for(int mask=0;mask<num;mask++){
            double u=0,v=0,w=0;int n=0;
            for(int j=0;j<g;j++){
                int sign=(mask&(1<<j))==0?1:-1;
                Tone t=rows.get(j);
                u+=sign*(t.x-ref[0]/g);v+=sign*(t.y-ref[1]/g);
                if(sign<0){w+=proj[j];n++;}
            }
            if(hypot(u,v)>=hypot(x,y)-1e-14)ge++;
            if(n>0){
                double l=w/n,r=(mean-w)/(g-n);
                lo[mask-1]=min(l,r);hi[mask-1]=max(l,r);
            }
        }
        Arrays.sort(lo);Arrays.sort(hi);
        int k=(int)ceil(.05*num)-1; // the trivial partition always qualifies
        try(var out=new PrintWriter("results/replication_sensitivity.csv",UTF_8)){
            out.println("reference_amplitude,projection,lower95,upper95,ge_reference_vector,patterns,p_reference_vector");
            out.printf("%.12g,%.12g,%.12g,%.12g,%d,%d,%.12g\n",a/g,mean/g,lo[k-1],hi[hi.length-k],ge,num,(double)ge/num);
        }
    }
    public static void main(String[] args)throws IOException{
        Locale.setDefault(Locale.ROOT);
        var series=new LinkedHashMap<String,List<Tone>>();
        series.put("0.0171,binned,20",read("weak","binned",20));
        series.put("0.0103,recovered,20",read("recheck","binned",20));
        series.put("0.0103,binned,40",read("other","binned",40));
        series.put("0.0103,filtered,20",read("other","filtered",20));
        try(var out=new PrintWriter("results/replication.csv",UTF_8);
            var groups=new PrintWriter("results/replication_groups.csv",UTF_8)){
            out.println("drive,mode,step_ns,axis,groups,records,real,imag,amplitude,phase_deg,cos_to_reference,ge,patterns,p_fixed");
            groups.println("drive,mode,step_ns,axis,duration_ns,records,real,imag");
            double[] ref=null;
            for(var e:series.entrySet()){
                var tone=write(e.getKey(),e.getValue(),"XYZ",ref,out);
                if(ref==null)ref=tone;
                if(e.getKey().contains("recovered"))sensitivity(e.getValue(),ref);
                for(String axis:new String[]{"X","Y","Z"})write(e.getKey(),e.getValue(),axis,ref,out);
                for(Tone a:e.getValue())groups.printf("%s,%s,%d,%d,%.12g,%.12g\n",
                    e.getKey(),a.axis,a.duration,a.n,a.x,a.y);
            }
        }
    }
}
