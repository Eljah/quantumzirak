package measure;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;
import static java.nio.charset.StandardCharsets.UTF_8;

/** Fixed-frequency signed projection using a reference from different records. */
public final class Holdout {
    static final int SEED=803018,DRAWS=199999;
    static void analyze(String name,List<Replicate.Tone> rows,double cx,double cy,boolean test,PrintWriter out,PrintWriter details){
        int n=rows.size(),records=0;
        double x=0,y=0,z=0; double[] q=new double[n];
        for(int j=0;j<n;j++){
            var v=rows.get(j); x+=v.x();y+=v.y();records+=v.n();
            q[j]=cx*v.x()+cy*v.y();z+=q[j];
            details.printf("%s,%s,%d,%d,%.12g,%.12g,%.12g\n",name,v.axis(),v.duration(),v.n(),v.x(),v.y(),q[j]);
        }
        out.printf("%s,%d,%d,%.12g,%.12g,%.12g,%.7f,%.12g,",name,n,records,x/n,y/n,hypot(x,y)/n,toDegrees(atan2(y,x)),z/n);
        if(test){
            int ge=0;Random rng=new Random(SEED);
            for(int b=0;b<DRAWS;b++){
                double s=0;for(double u:q)s+=rng.nextBoolean()?u:-u;
                if(s>=z)ge++;
            }
            out.printf("%d,%d,%d,%.8f\n",ge,DRAWS,SEED,(ge+1.0)/(DRAWS+1.0));
        }else out.println(",,,");
    }
    static List<Replicate.Tone> half(String file,int start,boolean shortRun)throws IOException{
        var rows=new ArrayList<Replicate.Tone>();
        var keys=new HashSet<String>();
        for(String line:Files.readAllLines(Path.of("data/"+file+"_steps.txt"))){
            String[] v=line.split(",");
            if(!v[0].equals("20")||!v[3].equals("binned"))continue;
            int t=Integer.parseInt(v[2]),n=Integer.parseInt(v[5]);
            if(!v[1].matches("[XYZ]")||t%100!=0||!keys.add(v[1]+t)||!v[4].equals("20")||
                (shortRun?(v.length!=86||t<2800||t>4300):(v.length!=166||t<4400||t>5000)))
                throw new IOException("input layout");
            double[] d=new double[80];
            for(int j=0;j<80;j++)d[j]=Double.parseDouble(v[6+start+j]);
            double avg=Arrays.stream(d).average().orElseThrow(),x=0,y=0;
            for(int j=0;j<80;j++){
                double a=2*PI*18*j/80,u=2.0/80*(d[j]/avg-1);
                x+=u*cos(a);y-=u*sin(a);
            }
            if(!Double.isFinite(x+y))throw new IOException("invalid sequence");
            rows.add(new Replicate.Tone(v[1],t,n,x,y));
        }
        if(rows.size()!=(shortRun?48:21))throw new IOException("missing records");
        return rows;
    }
    // Supplementary interval obtained by inverting a two-sided sign test.
    static void interval(List<Replicate.Tone> rows,double x,double y,double ref)throws IOException{
        int g=rows.size(),ge=0;
        double[] q=rows.stream().mapToDouble(t->x*t.x()+y*t.y()).toArray();
        double sum=Arrays.stream(q).sum();
        double[] lo=new double[DRAWS],hi=new double[DRAWS];
        Random rng=new Random(SEED);
        for(int b=0;b<DRAWS;b++){
            double s=0;int m=0;
            for(double t:q)if(rng.nextBoolean()){s+=t;m++;}
            if(m>0&&m<g){
                double left=s/m,right=(sum-s)/(g-m);
                lo[b]=min(left,right);hi[b]=max(left,right);
            }else{lo[b]=Double.NEGATIVE_INFINITY;hi[b]=Double.POSITIVE_INFINITY;}
            if(lo[b]<=ref&&hi[b]>=ref)ge++;
        }
        Arrays.sort(lo);Arrays.sort(hi);int k=(int)ceil(.05*(1+DRAWS))-1;
        try(var out=new PrintWriter("results/holdout_sensitivity.csv",UTF_8)){
            out.println("reference_amplitude,projection,lower95,upper95,ge_reference,draws,seed,p_reference");
            out.printf("%.12g,%.12g,%.12g,%.12g,%d,%d,%d,%.8f\n",ref,sum/g,lo[k-1],hi[DRAWS-k],ge,DRAWS,SEED,(ge+1.0)/(DRAWS+1.0));
        }
    }
    public static void main(String[] args)throws IOException{
        Locale.setDefault(Locale.ROOT);
        var ref=Replicate.read("weak","binned",20);
        double x=0,y=0;
        for(var a:ref){x+=a.x();y+=a.y();}
        double norm=hypot(x,y);x/=norm;y/=norm;
        try(var out=new PrintWriter("results/holdout.csv",UTF_8);
            var groups=new PrintWriter("results/holdout_groups.csv",UTF_8)){
            out.println("data,start_ns,end_ns,groups,records,real,imag,amplitude,phase_deg,projection,ge,draws,seed,p_positive");
            groups.println("data,start_ns,end_ns,axis,duration_ns,records,real,imag,projection");
            var fresh=half("short",0,true);
            analyze("short,800,2400",fresh,x,y,true,out,groups);
            interval(fresh,x,y,norm/ref.size());
            analyze("reference,800,2400",half("weak",0,false),x,y,false,out,groups);
            analyze("reference,2400,4000",half("weak",80,false),x,y,false,out,groups);
        }
    }
}
