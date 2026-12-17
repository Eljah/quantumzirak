package residual;

import java.util.*;
import static java.lang.StrictMath.*;
import static residual.Fit.*;
import static residual.Study.*;

final class Controls {
    static void run(List<Mode> modes,double chosen)throws Exception{
        // Exploratory. These test curves never enter the primary selection.
        try(var w=out("profile","file,f_mhz,n,base_mse,full_mse,gain,se")){
            for(double f:GRID)for(var m:modes){
                var s=evaluate(m,false,1,f,REAL,false,null);
                w.printf("%s,%.3f,%d,%.13f,%.13f,%.13f,%.13f%n",
                        m.file(),f,s.n(),s.base(),s.full(),s.gain(),s.se());
            }
        }
        try(var w=out("alternatives","target,order,choice,file,f_mhz,n,base_mse,full_mse,gain,se,hits,p")){
            for(int order:new int[]{0,1,2})for(Signal y:List.of(REAL,SHIFT)){
                if(y==SHIFT&&order!=1)continue;
                double opt=search(modes,order,y,null);
                for(String label:List.of("selected","primary","320ns")){
                    double f=switch(label){case "selected"->opt;case "primary"->chosen;default->3.125;};
                    if(label.equals("primary")&&opt==chosen)continue;
                    for(var m:modes){
                        var s=evaluate(m,false,order,f,y,true,null);
                        w.printf("%s,%d,%s,%s,%.3f,%d,%.13f,%.13f,%.13f,%.13f,%d,%.5f%n",
                                y==REAL?"real":"shift",order,label,m.file(),f,s.n(),s.base(),s.full(),s.gain(),s.se(),s.hits(),s.p());
                    }
                }
            }
        }
        // Perturb the response, leaving measured voltage noise and its covariance intact.
        // Trials reuse the same records and are sensitivity examples, not independent experiments.
        try(var w=out("injection","injected_mhz,rms,phase_deg,selected_mhz,min_gain,max_p,positive_modes,pass_all")){
            for(double injected:new double[]{3.125,6.25,9.25}){
                for(double rms:new double[]{.0025,.005,.01,.015,.02,.03}){
                    for(int phase=0;phase<360;phase+=45){
                        var y=new Signal(64,injected,rms,PI*phase/180);
                        double f=search(modes,1,y,null);
                        double low=Double.POSITIVE_INFINITY,maxP=0;
                        int pos=0;
                        for(var m:modes){
                            var s=evaluate(m,false,1,f,y,true,null);
                            low=min(low,s.gain());maxP=max(maxP,s.p());
                            if(s.gain()>0)pos++;
                        }
                        w.printf("%.3f,%.4f,%d,%.3f,%.13f,%.5f,%d,%d%n",
                                injected,rms,phase,f,low,maxP,pos,low>0&&maxP<.05?1:0);
                    }
                }
                w.flush();
            }
        }
    }
}
