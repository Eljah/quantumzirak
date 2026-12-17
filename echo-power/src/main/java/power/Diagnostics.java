package power;

import java.util.*;
import static power.Spectrum.*;
import static java.lang.StrictMath.*;

final class Diagnostics {
    static double ratio(Row r,double f,boolean hann){
        Value z=value(r,f),l=value(r,f-1/T),h=value(r,f+1/T);
        if(hann)return 2*z.hann()/(l.hann()+h.hann())-1;
        return 2*z.power()/(l.power()+h.power())-1;
    }
    static void run(Map<Key,List<Row>> m,Fourier ft,int k0)throws Exception{
        try(var lag=out("acf","file,prep,split,lag_ns,n,auto,i_lag,q_lag,iq,qi");
            var spec=out("spectrum","file,prep,split,k,f_mhz,n,i,q,re,im,coherency,hann");
            var probe=out("windows","file,prep,f_mhz,n,rect,rect_se,hann,hann_se")){
            for(var e:m.entrySet()){
                var key=e.getKey();var rows=e.getValue();
                int n=rows.stream().mapToInt(Row::n).sum();
                double[] v=new double[319];
                for(var r:rows)for(int j=0;j<v.length;j++)v[j]+=r.lag()[j]*r.n()/n;
                for(int j=0;j<64;j++){
                    double scale=64./(64-j);
                    lag.printf("%s,%s,%s,%d,%d,%.12f,%.12f,%.12f,%.12f,%.12f%n",key.file(),key.prep(),key.split(),40*j,n,
                        scale*(v[j]+v[64+j]),scale*v[j]/v[0],scale*v[64+j]/v[64],
                        scale*v[128+j]/sqrt(v[0]*v[64]),scale*v[j==0?128:191+j]/sqrt(v[0]*v[64]));
                }
                for(int j=0;j<=32;j++){
                    double i=0,q=0,re=0,im=0,h=0;
                    for(var r:rows){
                        var z=ft.table.get(r)[j];
                        double w=r.n()/(double)n;
                        i+=z.i()*w;q+=z.q()*w;re+=z.re()*w;im+=z.im()*w;h+=z.hann()*w;
                    }
                    spec.printf("%s,%s,%s,%d,%.9f,%d,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f%n",
                         key.file(),key.prep(),key.split(),j,j/T,n,i,q,re,im,hypot(re,im)/sqrt(i*q),h);
                }
                if(!key.training())for(double f:new double[]{3.125,5,k0/T,9.25,10.15625,10.9375}){
                    var a=stats(rows,r->ratio(r,f,false),false);var b=stats(rows,r->ratio(r,f,true),false);
                    probe.printf("%s,%s,%.9f,%d,%.12f,%.12f,%.12f,%.12f%n",
                        key.file(),key.prep(),f,n,a.contrast(),a.se(),b.contrast(),b.se());
                }
            }
        }
        try(var w=out("injection","rms_fraction,k,f_mhz,file,n,contrast,se,hits,p")){
            for(double a:new double[]{0,.0025,.005,.0075,.01,.0125,.015,.0175,.02,.025,.03,.04,.05}){
                int k=ft.pick(m,a);
                for(var e:m.entrySet()){
                    var key=e.getKey();
                    if(key.training()||!key.primary())continue;
                    var s=ft.profile(e.getValue(),k,a,true);
                    w.printf("%.4f,%d,%.9f,%s,%d,%.12f,%.12f,%d,%.5f%n",
                        a,k,k/T,key.file(),s.n(),s.contrast(),s.se(),s.hits(),s.p());
                }
            }
        }
    }
}
