package scan;

import java.util.*;
import java.io.*;
import static scan.Study.*;
import static java.lang.StrictMath.*;

/** One UR10 block = 2 ms dark time. Keep the block count integral. */
final class Window {
    record Point(int series,int blocks,double p,double w){}
    record Fit(double k,double scale,double chi){}
    static List<Point> points;
    static Fit evaluate(int source,double k,double us){
        Spin.Y high=new Spin.Y(k,0,us,90),low=new Spin.Y(k*Yb.R,0,us,90);
        double sy=0,ss=0,yy=0;
        for(var p:points)if(source==0||source==p.series){
            double v=(p.series==237?high:low).at(p.blocks);
            sy+=p.w*v*p.p;ss+=p.w*v*v;yy+=p.w*p.p*p.p;
        }
        double scale=max(0,min(1,sy/ss));
        return new Fit(k,scale,yy-2*scale*sy+sq(scale)*ss);
    }
    static final class Response {
        final Spin.Y pp,pk,mk,pl,ml;
        Response(double k,double us,double angle){
            pp=new Spin.Y(k,0,us,angle);
            pk=new Spin.Y(k+1e-5,0,us,angle);mk=new Spin.Y(k-1e-5,0,us,angle);
            pl=new Spin.Y(k,1e-4,us,angle);ml=new Spin.Y(k,-1e-4,us,angle);
        }
        double dk(int i){return (pk.at(i)-mk.at(i))/.00002;}
        double dl(int i){return (pl.at(i)-ml.at(i))/.0002;}
        int first(boolean rank4){
            int a=800,b=2050;
            if((rank4?dl(a):dk(a))>=0||(rank4?dl(b):dk(b))<=0)throw new AssertionError("bad bracket");
            while(b>a+1){
                int m=(a+b)/2;
                if((rank4?dl(m):dk(m))>0)b=m;else a=m;
            }
            return b;
        }
    }
    static void run()throws Exception{
        points=rows("yeh").stream().map(r->new Point(Integer.parseInt(r[0]),(int)round(val(r,2)*500),val(r,3),1/sq(val(r,4)))).toList();
        try(var w=out("yb_window","us,fit,k237,scale,sse,first_positive_k_s,first_positive_l_s,dk_90,dl_90,dk_35,dl_35");
            var u=out("yb_time","us,fit,t_s,p,dk,dl")){
            for(double us:new double[]{0,14.95,500/28.1}){
                for(String mode:new String[]{"both","237","202","nominal"}){
                    int source=mode.equals("237")?237:mode.equals("202")?202:0;
                    double k=mode.equals("nominal")?.13:min1(v->evaluate(source,v,us).chi,.07,.17,100);
                    Fit f=evaluate(source,k,us);
                    Response a=new Response(k,us,90),b=new Response(k,us,35);
                    int ii=a.first(false),jj=a.first(true);
                    w.printf("%.6f,%s,%.10f,%.10f,%.10f,%.3f,%.3f,%.8f,%.8f,%.8f,%.8f%n",us,mode,k,f.scale,f.chi,ii*.002,jj*.002,
                            f.scale*a.dk(575),f.scale*a.dl(575),f.scale*b.dk(575),f.scale*b.dl(575));
                    if(mode.equals("both")||mode.equals("nominal"))
                        for(int i=50;i<=1550;i+=5)
                            u.printf("%.6f,%s,%.3f,%.10f,%.10f,%.10f%n",us,mode,i*.002,f.scale*a.pp.at(i),f.scale*a.dk(i),f.scale*a.dl(i));
                }
            }
        }
    }
}
