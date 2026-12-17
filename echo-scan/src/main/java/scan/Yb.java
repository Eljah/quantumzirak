package scan;

import java.io.*;
import java.util.*;
import static scan.Study.*;
import static java.lang.StrictMath.*;

/** Fig. 7, Yeh et al. Only the 12 distinct markers enter the fit. */
final class Yb {
    record Point(int f,int id,double t,double p,double bar){}
    record Fit(double k,double c,double l,double ss,double rmse){}
    static final double R=sq(202./237.);
    static final double[] M={0,2,6,12},D={540./1320,-180./1320,-780./1320,420./1320},W={9,15,5,35};
    static double signal(double t,double k,double l){
        double a=0,b=0;
        for(int i=0;i<4;i++){
            double x=t*(M[i]*k+D[i]*l);
            a+=W[i]*cos(x);b+=W[i]*sin(x);
        }
        return (a*a+b*b)/4096;
    }
    static double weight(Point p,boolean bars){return bars?1/sq(p.bar):1;}
    static Fit solve(List<Point> points,boolean bars,double r,double k,double l,double c){
        double sum=0,sum2=0;
        if(Double.isNaN(c)){
            for(Point p:points){
                double z=signal(p.t,p.f==237?k:k*r,l),w=weight(p,bars);
                sum+=w*p.p*z;sum2+=w*z*z;
            }
            c=max(0,min(1,sum/sum2));
        }
        double ss=0,raw=0;
        for(Point p:points){
            double err=sq(c*signal(p.t,p.f==237?k:k*r,l)-p.p);
            ss+=weight(p,bars)*err;raw+=err;
        }
        return new Fit(k,c,l,ss,sqrt(raw/points.size()));
    }
    static Fit fit(List<Point> points,boolean bars,double r,double l){
        double k=min1(x->solve(points,bars,r,x,l,Double.NaN).ss,.04,.20,320);
        return solve(points,bars,r,k,l,Double.NaN);
    }
    static void single(PrintWriter w,boolean bars,int f,String mode,Fit m,double r){
        w.printf("%s,%s,%s,%s,%s,%.10f,%.10f,%.12f,%.12f%n",bars?"bars":"equal",f==0?"both":""+f,mode,
            f==202?"":String.format("%.10f",m.k),f==237?"":String.format("%.10f",m.k*r),m.c,m.l,m.ss,m.rmse);
    }
    static void envelope(List<Point> a,Fit main)throws IOException{
        try(var w=out("yb_envelope","series,point,channel,base,lo,hi,ratio")){
            for(String[] row:rows("signals"))if(row[0].equals("4")){
                boolean rank4=row[1].equals("lambda");double range=abs(val(row,4));
                for(var p:a){
                    double k=p.f==237?main.k:main.k*R;
                    java.util.function.DoubleUnaryOperator fn=
                            x->main.c*signal(p.t,k+(rank4?0:x),rank4?x:0);
                    double base=fn.applyAsDouble(0);
                    double lo=fn.applyAsDouble(min1(fn,-range,range,128));
                    double hi=fn.applyAsDouble(min1(x->-fn.applyAsDouble(x),-range,range,128));
                    w.printf("%d,%d,%s,%.11f,%.11f,%.11f,%.10f%n",p.f,p.id,row[1],base,lo,hi,max(hi-base,base-lo)/p.bar);
                }
            }
        }
    }
    static void run()throws IOException{
        List<Point> a=rows("yeh").stream().map(r->new Point(Integer.parseInt(r[0]),Integer.parseInt(r[1]),val(r,2),val(r,3),val(r,4))).toList();
        if(a.size()!=12)throw new AssertionError();
        try(var w=out("yb_fit","weighting,series,model,k237,k202,scale,lambda,sse,rmse");
            var u=out("yb_transfer","weighting,train,test,model,k_test,scale,sse,rmse");
            var v=out("yb_predictions","weighting,train,test,model,t_s,p,prediction,residual");
            var q=out("yb_static","weighting,lambda,k237,scale,sse,rmse");
            var z=out("yb_leave_one","weighting,omit_series,omit_point,k237,k202,exponent");
            var sl=out("yb_slide","point,t_s,p,slide_t,slide_p,diff_t,diff_p")){
            for(var r:rows("slide_points"))if(r[3].equals("free")){
                Point p=a.stream().filter(t->t.f==237&&t.id==Integer.parseInt(r[0])).findFirst().orElseThrow();
                sl.printf("%d,%.1f,%.6f,%.9f,%.9f,%.9f,%.9f%n",p.id,p.t,p.p,val(r,1),val(r,2),p.t-val(r,1),p.p-val(r,2));
            }
            for(boolean bars:new boolean[]{true,false}){
                String wt=bars?"bars":"equal";
                for(int f:new int[]{237,202}){
                    int g=439-f;
                    Fit train=fit(a.stream().filter(p->p.f==f).toList(),bars,1,0);
                    single(w,bars,f,"independent",train,1);
                    var test=a.stream().filter(p->p.f==g).toList();
                    for(String m:new String[]{"square","constant"}){
                        double k=train.k*(m.equals("square")?sq((double)g/f):1);
                        Fit score=solve(test,bars,1,k,0,train.c);
                        u.printf("%s,%d,%d,%s,%.11f,%.11f,%.11f,%.11f%n",wt,f,g,m,k,train.c,score.ss,score.rmse);
                        for(var p:test){
                            double y=train.c*signal(p.t,k,0);
                            v.printf("%s,%d,%d,%s,%.1f,%.6f,%.11f,%.11f%n",wt,f,g,m,p.t,p.p,y,p.p-y);
                        }
                    }
                }
                for(int i=-1;i<a.size();i++){
                    Point skip=i<0?null:a.get(i);
                    double k1=fit(a.stream().filter(p->p.f==237&&p!=skip).toList(),bars,1,0).k;
                    double k2=fit(a.stream().filter(p->p.f==202&&p!=skip).toList(),bars,1,0).k;
                    z.printf("%s,%d,%d,%.11f,%.11f,%.10f%n",wt,skip==null?0:skip.f,skip==null?0:skip.id,k1,k2,log(k2/k1)/log(202./237));
                }
                var main=fit(a,bars,R,0);
                single(w,bars,0,"square",main,R);
                single(w,bars,0,"constant",fit(a,bars,1,0),1);
                double l=min1(x->fit(a,bars,R,x).ss,-.6,.6,240);
                single(w,bars,0,"static",fit(a,bars,R,l),R);
                for(int j=-120;j<=120;j++){
                    Fit m=fit(a,bars,R,j*.005);
                    q.printf("%s,%.4f,%.11f,%.11f,%.11f,%.11f%n",wt,m.l,m.k,m.c,m.ss,m.rmse);
                }
                if(bars)envelope(a,main);
            }
        }
    }
}
