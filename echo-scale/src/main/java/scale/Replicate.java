package scale;

import java.io.*;
import java.util.*;
import static java.lang.Math.*;
import static scale.Cost.*;

public final class Replicate {
    static Map<String,Circuit> load(String name)throws IOException{
        var data=new TreeMap<String,Circuit>();
        for(var v:rows("willow_cells"))data.computeIfAbsent(v[0],Circuit::new).read(v);
        for(var v:rows("willow_cuts"))data.get(v[0]).length=num(v,1);
        for(var c:data.values())c.policy();
        for(var v:rows(name))data.get(v[0]).timing(v);
        for(Circuit c:data.values())for(double[] v:c.samples)for(double x:v)require(x>0);
        return data;
    }
    public static void main(String[] args)throws Exception{
        Locale.setDefault(Locale.ROOT);
        var runs=List.of(load("time_willow"),load("time_repeat"));
        var groups=new TreeMap<String,List<Circuit>>();
        for(var s:runs.get(0).values())groups.computeIfAbsent(s.group,k->new ArrayList<>()).add(s);
        for(var g:groups.values())g.sort(Comparator.comparingInt(c->c.cycles));
        try(var tab=out("replay","run,key,MWPM_us,Corr_us,Mix_us,corr_in_mix,clicks");
            var totals=out("totals","run,n,MWPM_us,Corr_us,Mix_us,savings_pct,mean_saving_pct,faster,goal,MWPM_pct,Corr_pct,Mix_pct,route_pct,MWPM_half,Corr_half,Mix_half");
            var models=out("robust","run,method,model,mae_log,error_factor,power_beats_exp_groups")){
            for(int r=0;r<runs.size();r++){
                var records=runs.get(r);int n=records.size(),goal=0,fast=0;
                double[] us=new double[3],acc=new double[3];int[] half=new int[3];double reduction=0,route=0;
                for(var s:records.values()){
                    tab.printf("%d,%s,%.10f,%.10f,%.10f,%d,%d%n",r+1,s.key,s.time(0),s.time(1),s.time(2),s.selected,s.totalClicks);
                    double[] a={s.eval.base,s.eval.base+s.eval.gain,s.mix};
                    for(int m=0;m<3;m++){us[m]+=s.time(m)/n;acc[m]+=a[m]/(1000*n);if(a[m]>=50000)half[m]++;}
                    if(s.time(2)<s.time(1))fast++;
                    reduction+=100*(1-s.time(2)/s.time(1))/n;
                    if(s.gap<=1+1e-10)goal++;
                    route+=s.use/(1000*n);
                }
                totals.printf("%d,%d,%.9f,%.9f,%.9f,%.8f,%.8f,%d,%d,%.9f,%.9f,%.9f,%.9f,%d,%d,%d%n",
                    r+1,n,us[0],us[1],us[2],100*(1-us[2]/us[1]),reduction,fast,goal,acc[0],acc[1],acc[2],route,half[0],half[1],half[2]);
                for(int m=0;m<3;m++){
                    double[] error=new double[5];int wins=0;
                    for(var g:groups.values()){
                        double[] x=new double[8],y=new double[8],per=new double[8],err=new double[5];
                        for(int j=0;j<8;j++){
                            var t=records.get(g.get(j).key);
                            x[j]=t.length;y[j]=t.time(m);per[j]=y[j]/x[j];
                        }
                        for(int k=0;k<5;k++){
                            Law model=k==4?fit(x,per,1,6):fit(x,y,k,6);
                            for(int i=6;i<8;i++)err[k]+=loss(y[i],model.predict(x[i])*(k==4?x[i]:1))/2;
                            error[k]+=err[k]/groups.size();
                        }
                        if(err[0]<err[1])wins++;
                    }
                    for(int k=0;k<5;k++)models.printf("%d,%s,%s,%.10f,%.10f,%d%n",r+1,METHODS[m],
                        k==4?"L_times_exp":MODELS[k],error[k],exp(error[k]),wins);
                }
            }
        }
    }
}
