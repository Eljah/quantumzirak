package power;

import java.util.*;
import java.nio.file.*;
import static java.lang.StrictMath.*;
import static power.Spectrum.*;

/** Exploratory prediction of the cross spectrum from just a few training lags. */
final class Memory {
    static double[] pooled(List<Row> rows,int d){
        double[] a=new double[319];int n=0;
        for(Row r:rows){
            n+=r.n();
            for(int j=0;j<=d;j++){
                for(int offset:new int[]{0,64,128})a[offset+j]+=r.lag()[offset+j]*r.n();
                if(j>0)a[191+j]+=r.lag()[191+j]*r.n();
            }
        }
        for(int j=0;j<a.length;j++)a[j]/=n;
        return a;
    }
    static Value at(double[] a,int k){return value(new Row(0,0,0,0,0,0,a),k/T);}
    static double rho(Value v){return hypot(v.re(),v.im())/sqrt(v.i()*v.q());}
    static void run()throws Exception{
        var data=read();
        try(var w=out("short","file,prep,max_lag_ns,relative_error,rho_23_test,rho_23_pred,peak_k,peak_rho")){
            for(var key:data.keySet())if(key.training()){
                var b=pooled(data.get(new Key(key.file(),key.prep(),"test")),63);
                for(int d:new int[]{0,1,2,4,8,16,63}){
                    var a=pooled(data.get(key),d);
                    double err=0,den=0,peak=-1;int idx=0;
                    for(int k=8;k<=29;k++){
                        var u=at(a,k);var v=at(b,k);
                        err+=pow(u.re()-v.re(),2)+pow(u.im()-v.im(),2);
                        den+=v.re()*v.re()+v.im()*v.im();
                        if(rho(v)>peak){peak=rho(v);idx=k;}
                    }
                    w.printf("%s,%s,%d,%.10f,%.10f,%.10f,%d,%.10f%n",key.file(),key.prep(),d*40,
                        sqrt(err/den),rho(at(b,23)),rho(at(a,23)),idx,peak);
                }
            }
        }
        fold();
    }
    record Bin(double i,double q,double re,double im){
        double coeff(){return hypot(re,im)/sqrt(i*q);}
        Bin combine(Bin b,double a1,double a2){
            return new Bin(i*a1+b.i*a2,q*a1+b.q*a2,re*a1+b.re*a2,im*a1+b.im*a2);
        }
        double norm(){return hypot(re,im);}
    }
    static void fold()throws Exception{
        var spectra=new LinkedHashMap<String,List<Bin>>();
        var lines=Files.readAllLines(Path.of("data/native.csv"));
        for(String s:lines.subList(1,lines.size())){
            String[] a=s.split(",");
            var v=spectra.computeIfAbsent(a[0],t->new ArrayList<>());
            if(Integer.parseInt(a[1])!=v.size()||!a[2].equals("23600"))throw new IllegalStateException("native");
            v.add(new Bin(Double.parseDouble(a[3]),Double.parseDouble(a[4]),Double.parseDouble(a[5]),Double.parseDouble(a[6])));
        }
        try(var w=out("fold","k,f_mhz,alias_mhz,native,folded,even,odd,pair,predicted,native_im,folded_im,weight,actual_im,predicted_im,residual_norm,observed_norm")){
            for(int k=0;k<=32;k++){
                var u=spectra.get("native").get(k);
                var r=spectra.get("native").get(64-k);
                var b=new Bin(r.i,r.q,r.re,-r.im);
                var e=spectra.get("even").get(k);var o=spectra.get("odd").get(k);
                var obs=spectra.get("pair").get(k);
                Bin err=e.combine(o,1,1).combine(u.combine(b,.5,.5),1,-1);
                if(max(max(abs(err.i),abs(err.q)),err.norm())>3e-10)throw new IllegalStateException("alias identity");
                double weight=pow(cos(PI*k/128),2);
                // Ignore correlations between distinct Fourier bins solely for this prediction.
                var pred=u.combine(b,weight/4,(1-weight)/4);
                w.printf("%d,%.9f,%.9f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f%n",
                        k,k/T,(64-k)/T,u.coeff(),b.coeff(),e.coeff(),o.coeff(),obs.coeff(),pred.coeff(),
                        u.im,b.im,weight,obs.im,pred.im,obs.combine(pred,1,-1).norm(),obs.norm());
            }
        }
    }
}
