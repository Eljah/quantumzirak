package speed;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.StrictMath.*;
import static java.util.Locale.ROOT;

/** Reanalysis of Fig. 5 in Suter et al., Mol. Phys. 61 (1987).
 * kHz for rotating-frame frequencies; phases in cycles.
 * The plotted central point is never divided by its digitized abscissa.
 */
public final class Mag {
    private record Setup(String panel,double theta,double drive,double left,double right,
                         double xm,double xp,double y1l,double y1r,double y2l,double y2r){}
    private record Mark(int id,double x,double y){}
    private record Point(int id,double d,double v){}
    private record Variant(String name,double dx,double dy,boolean shear){}
    private static List<String[]> load(String suffix)throws IOException{
        return Files.readAllLines(Path.of("data/mag_"+suffix+".csv")).stream().skip(1)
                .map(s->s.split(",")).toList();
    }
    private static PrintWriter out(String suffix,String head)throws IOException{
        PrintWriter p=new PrintWriter(Files.newBufferedWriter(Path.of("results/mag_"+suffix+".csv")));
        p.println(head);return p;
    }
    private static List<Point> scale(Setup s,List<Mark> marks,Variant var){
        var z=new ArrayList<Point>();
        for(Mark m:marks){
            double x=m.x+var.dx,y=m.y+var.dy;
            double a=var.shear?(x-s.left)/(s.right-s.left):.5;
            double y1=s.y1l+(s.y1r-s.y1l)*a,y2=s.y2l+(s.y2r-s.y2l)*a;
            z.add(new Point(m.id,2*(x-s.xm)/(s.xp-s.xm)-1,1+(y1-y)/(y1-y2)));
        }
        return z;
    }
    private static double theory(Setup s,double d,double drive,boolean exact){
        double theta=toRadians(s.theta);
        return exact?d+hypot(drive,drive/tan(theta)-d):drive/sin(theta)+d*(1-cos(theta));
    }
    private static double loss(Setup s,List<Point> pts,boolean exact,double drive,int exclude){
        double rss=0;
        for(Point p:pts)if(p.id!=exclude){
            double e=theory(s,p.d,drive,exact)-p.v;rss+=e*e;
        }
        return rss;
    }
    private static double tune(Setup s,List<Point> pts,boolean exact,int exclude){
        // Single scale parameter; vary B1 together with detuning at fixed tilt.
        double lo=.8,hi=1.5;
        for(int j=0;j<65;j++){
            double a=(2*lo+hi)/3,b=(lo+2*hi)/3;
            if(loss(s,pts,exact,a,exclude)<loss(s,pts,exact,b,exclude))hi=b;else lo=a;
        }
        return (lo+hi)/2;
    }
    private static double averageBias(Setup s,List<Point> p,boolean exact,int exclude){
        return p.stream().filter(x->x.id!=exclude).mapToDouble(x->x.v-theory(s,x.d,s.drive,exact))
                .average().orElseThrow();
    }
    private static double sq(double v){return v*v;}
    private static String opt(int id,double v){return id==0?"":String.format(ROOT,"%.8f",v);}
    private static void compute(Setup s,List<Point> pts,Variant var,PrintWriter singles,
                                PrintWriter pairs,PrintWriter summary){
        boolean main=var.name.equals("base");
        for(boolean exact:new boolean[]{false,true}){
            double b=tune(s,pts,exact,-1),offset=averageBias(s,pts,exact,-1);
            double cv=0,pcv=0,offcv=0;
            for(Point p:pts){
                double pred=theory(s,p.d,tune(s,pts,exact,p.id),exact);
                double v0=theory(s,p.d,s.drive,exact);
                cv+=sq(p.v-pred);offcv+=sq(p.v-v0-averageBias(s,pts,exact,p.id));
                if(p.id!=0)pcv+=sq((p.v-pred)/abs(p.d));
                if(main){
                    double f=abs(p.d);
                    singles.printf(ROOT,"%s,%.1f,%d,%s,%.8f,%.8f,%.8f,%.8f,%s,%s,%s%n",
                            s.panel,s.theta,p.id,exact?"exact":"adiabatic",p.d*1000,p.v*1000,
                            v0*1000,pred*1000,opt(p.id,p.v/f),opt(p.id,v0/f),opt(p.id,pred/f));
                }
            }
            int n=pts.size();
            summary.printf(ROOT,"%s,%s,%s,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f%n",
                    s.panel,var.name,exact?"exact":"adiabatic",
                    1000*sqrt(loss(s,pts,exact,s.drive,-1)/n),1000*offset,1000*sqrt(offcv/n),
                    1000*b,1000*sqrt(loss(s,pts,exact,b,-1)/n),1000*sqrt(cv/n),sqrt(pcv/(n-1)));
        }
        if(main)for(int j=1;j<=5;j++){
            Point lo=pts.get(5-j),hi=pts.get(5+j);
            if(lo.id!=j||hi.id!=j||lo.d>=0||hi.d<=0)throw new IllegalArgumentException();
            double d=hi.d-lo.d;
            pairs.printf(ROOT,"%s,%.1f,%d,%.7f,%.7f,%.7f",s.panel,s.theta,j,1000*lo.d,1000*hi.d,500*d);
            for(String model:new String[]{"data","adiabatic","exact"}){
                double a=model.equals("data")?lo.v:theory(s,lo.d,s.drive,model.equals("exact"));
                double b=model.equals("data")?hi.v:theory(s,hi.d,s.drive,model.equals("exact"));
                // Solve nu(d)=D+G*d on this pair; the two |d| may differ.
                pairs.printf(ROOT,",%.7f,%.8f",1000*(a*hi.d-b*lo.d)/d,(b-a)/d);
            }
            pairs.println();
        }
    }
    public static void run()throws IOException{
        var marks=load("markers");
        if(marks.size()!=22)throw new IOException("Need two 11-point sets");
        try(var p=out("points","panel,theta_deg,pair_id,model,d_Hz,v_Hz,v_nominal_Hz,v_heldout_Hz,turn_data_cycles,turn_nominal_cycles,turn_heldout_cycles");
            var q=out("pairs","panel,theta_deg,pair_id,minus_Hz,plus_Hz,abs_mean_Hz,D_data_Hz,G_data_cycles,D_ad_Hz,G_ad_cycles,D_exact_Hz,G_exact_cycles");
            var r=out("scores","panel,variant,model,rms_nominal_Hz,offset_Hz,cv_offset_Hz,drive_fit_Hz,rms_fit_Hz,cv_drive_Hz,cv_turn_cycles")){
            for(String[] t:load("ticks")){
                double[] a=Arrays.stream(t).skip(1).mapToDouble(Double::parseDouble).toArray();
                var s=new Setup(t[0],a[0],a[1],a[2],a[3],a[4],a[5],a[6],a[7],a[8],a[9]);
                var points=marks.stream().filter(m->m[0].equals(s.panel)).map(m->new Mark(
                        Integer.parseInt(m[1]),Double.parseDouble(m[2]),Double.parseDouble(m[3]))).toList();
                var variants=new ArrayList<Variant>();
                variants.add(new Variant("base",0,0,true));
                variants.add(new Variant("flat",0,0,false));
                for(int x:new int[]{-3,0,3})for(int y:new int[]{-3,0,3})if(x!=0||y!=0)
                    variants.add(new Variant("x"+x+"y"+y,x,y,true));
                for(var v:variants)compute(s,scale(s,points,v),v,p,q,r);
            }
        }
    }
    public static void main(String[] args)throws Exception{run();}
}
