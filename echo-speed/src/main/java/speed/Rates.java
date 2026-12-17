package speed;

import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import static java.lang.StrictMath.*;

/** Frequency and amplitude controls. Coordinates from Wang et al., US20250314721A1 Figs. 12-14. */
public final class Rates {
    private static final Locale EN = Locale.ROOT;
    private record Tick(int fig,String axis,double pixel,double value){}
    private record Mark(int fig,String ch,double x,double y,double mid){}
    private record Line(double a,double b){
        double at(double x){return a+b*x;}
    }
    private static Line fit(double[] x,double[] y,int omit,boolean constant){
        double sx=0,sy=0,sxx=0,sxy=0;
        int n=0;
        for(int i=0;i<x.length;i++)if(i!=omit){
            n++;sx+=x[i];sy+=y[i];sxx+=x[i]*x[i];sxy+=x[i]*y[i];
        }
        double b=constant?0:(n*sxy-sx*sy)/(n*sxx-sx*sx);
        return new Line((sy-b*sx)/n,b);
    }
    private static Line scale(List<Tick> ticks,int fig,String axis,int mask){
        var t=ticks.stream().filter(k->k.fig==fig&&k.axis.equals(axis)).toList();
        double[] x=new double[t.size()],y=new double[t.size()];
        for(int i=0;i<x.length;i++){
            x[i]=t.get(i).pixel+(mask<0?0:((mask&(1<<i))==0?-1:1));y[i]=t.get(i).value;
        }
        return fit(x,y,-1,false);
    }
    private static PrintWriter csv(String name,String header)throws Exception{
        PrintWriter out=new PrintWriter(Files.newBufferedWriter(Path.of("results/rates_"+name+".csv")));
        out.println(header);return out;
    }
    private static void compare(PrintWriter out,int fig,String method,String field,
                                double[] x,double[] y){
        for(String model:new String[]{"constant","linear","inverse"}){
            double[] z=x.clone();
            if(model.equals("inverse"))for(int i=0;i<z.length;i++)z[i]=1/z[i];
            boolean constant=model.equals("constant");
            Line p=fit(z,y,-1,constant);
            double sum=0,cv=0;
            for(int i=0;i<x.length;i++){
                sum+=pow(y[i]-p.at(z[i]),2);
                cv+=pow(y[i]-fit(z,y,i,constant).at(z[i]),2);
            }
            out.printf(EN,"%d,%s,%s,%s,%.10f,%.10f,%.10f,%.10f%n",
                fig,method,field,model,p.a,p.b,sqrt(sum/x.length),sqrt(cv/x.length));
        }
    }
    private static void corners(PrintWriter out,List<Tick> ticks,int fig,List<Mark> xx,List<Mark> yy){
        // Deliberately perturb each of three ordinate ticks by one pixel
        // and each of the four endpoint ordinates by two pixels.
        int last=xx.size()-1;
        for(int m=0;m<128;m++){
            Line sy=scale(ticks,fig,"y",m);
            double[] a={xx.get(0).y, yy.get(0).y, xx.get(last).y, yy.get(last).y};
            for(int j=0;j<a.length;j++)a[j]=sy.at(a[j]+((m&(8<<j))==0?-2:2));
            out.printf(EN,"%d,%d,%.9f,%.9f,%.9f,%.9f%n",
                 fig,m,a[2]-a[0],a[3]-a[1],100*(hypot(a[2],a[3])/hypot(a[0],a[1])-1),
                 toDegrees(atan2(a[3],a[2])-atan2(a[1],a[0])));
        }
    }
    public static void run()throws Exception{
        List<Tick> ticks=new ArrayList<>();
        List<Mark> marks=new ArrayList<>();
        for(String s: Files.readAllLines(Path.of("data/rates_ticks.csv"))){
            if(s.startsWith("fig,"))continue;
            String[] v=s.split(",");
            ticks.add(new Tick(Integer.parseInt(v[0]),v[1],Double.parseDouble(v[2]),Double.parseDouble(v[3])));
        }
        for(String s: Files.readAllLines(Path.of("data/rates_marks.csv"))){
            if(s.startsWith("fig,"))continue;
            String[] v=s.split(",");
            marks.add(new Mark(Integer.parseInt(v[0]),v[1],Double.parseDouble(v[3]),Double.parseDouble(v[4]),Double.parseDouble(v[5])));
        }
        if(marks.size()!=27||ticks.size()!=28)throw new IllegalArgumentException("source rows");
        try(var cal=csv("cal","method,field_nT,delay_ns,intercept_ns,slope_ns_nT,fit_ns");
            var vector=csv("vector","fig,method,setting,Bx_nT,By_nT,norm_nT,angle_deg");
            var fit=csv("fits","fig,method,variable,model,intercept,slope,rms,leave_one_out_rms");
            var stress=csv("stress","fig,mask,delta_x_nT,delta_y_nT,delta_norm_pct,delta_angle_deg");
            var diag=csv("summary","fig,method,delta_x_nT,delta_y_nT,delta_norm_pct,delta_angle_deg,angle_slope_deg_unit")) {
            for(int fig:new int[]{12,13,14}){
                Line sx=scale(ticks,fig,"x",-1),sy=scale(ticks,fig,"y",-1);
                var xx=marks.stream().filter(q->q.fig==fig&&!q.ch.equals("By")).toList();
                var yy=marks.stream().filter(q->q.fig==fig&&q.ch.equals("By")).toList();
                int n=xx.size();
                if(fig>12)corners(stress,ticks,fig,xx,yy);
                for(boolean mid:new boolean[]{false,true}){
                    String method=mid?"mid":"centroid";
                    double[] axis=new double[n],bx=new double[n],by=new double[n],norm=new double[n],angle=new double[n];
                    for(int i=0;i<n;i++){
                        Mark a=xx.get(i);
                        axis[i]=sx.at(a.x);
                        bx[i]=sy.at(mid?a.mid:a.y);
                        if(fig==12)continue;
                        Mark b=yy.get(i);
                        axis[i]=.5*(axis[i]+sx.at(b.x));
                        by[i]=sy.at(mid?b.mid:b.y);
                        norm[i]=hypot(bx[i],by[i]);
                        angle[i]=toDegrees(atan2(by[i],bx[i]));
                        vector.printf(EN,"%d,%s,%.9f,%.9f,%.9f,%.9f,%.9f%n",
                                fig,method,axis[i],bx[i],by[i],norm[i],angle[i]);
                    }
                    if(fig==12){
                        Line p=fit(axis,bx,-1,false);
                        for(int i=0;i<n;i++)cal.printf(EN,"%s,%.9f,%.9f,%.9f,%.9f,%.9f%n",
                            method,axis[i],bx[i],p.a,p.b,p.at(axis[i]));
                        continue;
                    }
                    compare(fit,fig,method,"Bx_nT",axis,bx);
                    compare(fit,fig,method,"By_nT",axis,by);
                    compare(fit,fig,method,"norm_nT",axis,norm);
                    compare(fit,fig,method,"angle_deg",axis,angle);
                    diag.printf(EN,"%d,%s,%.9f,%.9f,%.9f,%.9f,%.10f%n",
                            fig,method,bx[n-1]-bx[0],by[n-1]-by[0],
                            100*(norm[n-1]/norm[0]-1),angle[n-1]-angle[0],
                            fit(axis,angle,-1,false).b);
                }
            }
        }
    }
    public static void main(String[] args)throws Exception{run();}
}
