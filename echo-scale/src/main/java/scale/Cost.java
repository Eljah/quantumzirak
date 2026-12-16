package scale;

import java.nio.file.*;
import java.io.*;
import java.util.*;
import static java.lang.Math.*;
import static java.nio.charset.StandardCharsets.UTF_8;

/** Reconstruct routing, validate timing samples, predict the two unobserved lengths per stratum. */
public final class Cost {
    static final String[] METHODS={"MWPM","Corr","Mix"};
    static final String[] AXES={"detectors","cycles"};
    static final String[] MODELS={"power","exp","linear","origin"};
    static final int HALF=100000;
    static void require(boolean ok){if(!ok)throw new IllegalArgumentException("Willow input, timing or prediction mismatch");}
    static List<String[]> rows(String s)throws IOException{
        return Files.readAllLines(Path.of("data/"+s+".csv")).stream().skip(1).map(t->t.split(",")).toList();
    }
    static PrintWriter out(String s,String header)throws IOException{
        PrintWriter w=new PrintWriter("results/cost_"+s+".csv",UTF_8);
        w.println(header);return w;
    }
    static int num(String[] v,int j){return Integer.parseInt(v[j]);}
    static double median(double[] a){
        double[] v=a.clone();Arrays.sort(v);return v[v.length/2];
    }
    static class Cell {
        int n,base,gain,changes;
        void add(String[] v){
            n+=num(v,4);base+=num(v,5);gain+=num(v,6)-num(v,5);changes+=num(v,7)+num(v,8);
            require(num(v,6)-num(v,5)==num(v,7)-num(v,8));
        }
    }
    record Score(long a,long b) implements Comparable<Score>{
        public int compareTo(Score other){return Long.compare(a*other.b,b*other.a);}
    }
    static class Circuit {
        String key,group;
        int cycles,length,quota,draws,selected,totalClicks,edges;
        Cell[] train=new Cell[5],test=new Cell[5];
        Cell fit=new Cell(),eval=new Cell();
        double[] probs=new double[5];
        double use,mix,gap,gapSE;
        double[][] samples=new double[3][5],wall=new double[3][5];
        boolean[][] slots=new boolean[5][3];
        Circuit(String key){
            this.key=key;String[] p=key.split("_");
            int t=Integer.parseInt(key.substring(1,2)),r=Integer.parseInt(p[1].substring(2));
            group="t"+t+"_"+p[2];cycles=1+t*(2*r+1);
            Arrays.setAll(train,i->new Cell());Arrays.setAll(test,i->new Cell());
        }
        void read(String[] v){
            boolean learn=v[1].equals("train");require(learn||v[1].equals("test"));
            (learn?fit:eval).add(v);(learn?train:test)[num(v,2)].add(v);
        }
        void policy(){
            require(fit.n==HALF&&eval.n==HALF);
            var rank=new TreeMap<Score,List<Integer>>(Comparator.reverseOrder());
            for(int i=0;i<5;i++){
                Cell c=train[i];
                Score score=new Score(200L*c.gain+fit.gain,200L*(c.n+500));
                rank.computeIfAbsent(score,k->new ArrayList<>()).add(i);
            }
            for(int b:new int[]{0,10,25,50,75,100}){
                quota=b;int rest=HALF*b/100;double added=0;
                for(var group:rank.values()){
                    int n=0;for(int j:group)n+=train[j].n;
                    double p=n==0?(rest>0?1:0):min(n,rest)/(double)n;
                    rest-=min(rest,n);
                    for(int j:group){probs[j]=p;added+=train[j].gain*p;}
                }
                require(rest==0);
                if(fit.gain-added<=750+1e-9)break;
            }
            double sum=0,sum2=0;
            for(int j=0;j<5;j++){
                use+=probs[j]*test[j].n;
                sum+=(1-probs[j])*test[j].gain;
                sum2+=pow(1-probs[j],2)*test[j].changes;
            }
            mix=eval.base+eval.gain-sum;gap=sum/1000;
            gapSE=100*sqrt(max(0,sum2-sum*sum/HALF)/(HALF*(HALF-1.0)));
        }
        void timing(String[] v){
            require(num(v,1)==length&&num(v,3)==quota&&num(v,12)==0);
            int m=Arrays.asList(METHODS).indexOf(v[7]),t=num(v,8)-1,slot=num(v,9)-1;
            require(m>=0&&samples[m][t]==0&&!slots[t][slot]);
            slots[t][slot]=true;
            if(draws==0){edges=num(v,2);draws=num(v,6);selected=num(v,4);totalClicks=num(v,5);}
            require(draws==2048&&num(v,6)==draws&&num(v,4)==selected&&num(v,5)==totalClicks&&num(v,2)==edges);
            samples[m][t]=Long.parseLong(v[10])/(1000.0*draws);
            wall[m][t]=Long.parseLong(v[11])/(1000.0*draws);
        }
        double time(int m){return median(samples[m]);}
        void publish(PrintWriter q,PrintWriter timing,PrintWriter p){
            q.printf("%s,%s,%d,%d,%d,%.9f,%.9f,%.9f,%.9f,%.9f,%d,%.10f,%.10f,%.10f%n",
                key,group,cycles,length,quota,use/1000,eval.base/1000.,(eval.base+eval.gain)/1000.,
                mix/1000,gap,gap<=1+1e-10?1:0,time(0),time(1),time(2));
            for(int j=0;j<5;j++)
                p.printf("%s,%d,%d,%d,%d,%.12f,%d,%d,%.10f%n",key,j,quota,train[j].n,train[j].gain,
                    probs[j],test[j].n,test[j].gain,gapSE);
            for(int m=0;m<3;m++){
                for(int i=0;i<5;i++)require(slots[i][m]&&samples[m][i]>0&&wall[m][i]>0);
                double[] a=samples[m].clone();Arrays.sort(a);
                timing.printf("%s,%s,%d,%d,%d,%d,%.8f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f%n",key,
                    METHODS[m],length,edges,draws,selected,totalClicks/(double)draws,
                    a[0],a[1],a[2],a[3],a[4],median(wall[m]));
            }
        }
    }
    record Law(int model,double intercept,double slope){
        double predict(double n){
            double v=intercept+slope*(model==0?log(n):n);
            return model<2?exp(v):v;
        }
    }
    static Law fit(double[] xx,double[] yy,int k,int n){
        double ax=0,ay=0,xx2=0,xy=0;
        for(int j=0;j<n;j++){
            double x=k==0?log(xx[j]):xx[j],y=k<2?log(yy[j]):yy[j];
            ax+=x;ay+=y;xx2+=x*x;xy+=x*y;
        }
        double slope=k==3?xy/xx2:(xy-ax*ay/n)/(xx2-ax*ax/n);
        return new Law(k,k==3?0:(ay-slope*ax)/n,slope);
    }
    static double loss(double y,double pred){
        require(pred>0&&y>0);return abs(log(pred/y));
    }
    static class Summary {
        int n;double err,rolling,fullSlope;double[] repeat=new double[5];
        void row(String key,PrintWriter out){
            for(int j=0;j<5;j++)repeat[j]/=n;
            out.printf("%s,%d,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f%n",key,n,
                err/n,exp(err/n),rolling/n,fullSlope/n,Arrays.stream(repeat).min().orElseThrow(),
                Arrays.stream(repeat).max().orElseThrow());
        }
    }
    static void scaling(Map<String,List<Circuit>> groups)throws IOException{
        var sums=new TreeMap<String,Summary>();
        try(var models=out("models","stratum,method,axis,model,train_n,test_n,intercept,slope,mae_log");
            var preds=out("predict","stratum,method,axis,model,train_n,key,x,measured_us,predicted_us,absolute_log_error");
            var full=out("full","stratum,method,axis,model,intercept,slope,factor_doubling_min,factor_doubling_halfmax,rolling_mae_log");
            var summary=out("summary","method,axis,model,strata,mae_log,error_factor,rolling_mae_log,mean_full_slope,min_repeat_mae,max_repeat_mae")){
            for(var e:groups.entrySet()){
                var g=e.getValue();require(g.size()==8);g.sort(Comparator.comparingInt(t->t.cycles));
                for(int m=0;m<3;m++)for(String axis:AXES){
                    double[] x=new double[8],y=new double[8];
                    for(int i=0;i<8;i++){
                        x[i]=axis.equals("cycles")?g.get(i).cycles:g.get(i).length;y[i]=g.get(i).time(m);
                        require(i==0||x[i]>x[i-1]);
                    }
                    for(int k=0;k<4;k++){
                        String key=METHODS[m]+","+axis+","+MODELS[k],prefix=e.getKey()+","+key;
                        Law f=fit(x,y,k,6),all=fit(x,y,k,8);
                        double err=0,rolling=0;
                        for(int n=4;n<8;n++){
                            var law=fit(x,y,k,n);
                            rolling+=loss(y[n],law.predict(x[n]))/4;
                            for(int j=n;j<(n==6?8:n+1);j++){
                                double p=law.predict(x[j]),a=loss(y[j],p);
                                preds.printf("%s,%d,%s,%.0f,%.10f,%.10f,%.10f%n",prefix,n,g.get(j).key,x[j],y[j],p,a);
                                if(n==6)err+=a/2;
                            }
                        }
                        models.printf("%s,6,2,%.14g,%.14g,%.12g%n",prefix,f.intercept,f.slope,err);
                        full.printf("%s,%.14g,%.14g,%.10f,%.10f,%.10f%n",prefix,all.intercept,all.slope,
                            all.predict(2*x[0])/all.predict(x[0]),all.predict(x[7])/all.predict(x[7]/2),rolling);
                        var a=sums.computeIfAbsent(key,z->new Summary());a.n++;a.err+=err;a.rolling+=rolling;a.fullSlope+=all.slope;
                        for(int r=0;r<5;r++){
                            double[] rep=new double[8];for(int i=0;i<8;i++)rep[i]=g.get(i).samples[m][r];
                            Law u=fit(x,rep,k,6);
                            for(int i=6;i<8;i++)a.repeat[r]+=loss(rep[i],u.predict(x[i]))/2;
                        }
                    }
                }
            }
            for(var e:sums.entrySet())e.getValue().row(e.getKey(),summary);
        }
    }
    public static void main(String[] args)throws Exception{
        Locale.setDefault(Locale.ROOT);Files.createDirectories(Path.of("results"));
        var data=new TreeMap<String,Circuit>();
        for(var v:rows("willow_cells"))data.computeIfAbsent(v[0],Circuit::new).read(v);
        require(data.size()==32);
        for(var v:rows("willow_cuts"))data.get(v[0]).length=num(v,1);
        for(var c:data.values())c.policy();
        for(var v:rows("time_willow"))data.get(v[0]).timing(v);
        var groups=new TreeMap<String,List<Circuit>>();
        try(var q=out("quality","key,stratum,cycles,detectors,quota_pct,route_pct,MWPM_pct,Corr_pct,Mix_pct,gap_pp,goal,MWPM_us,Corr_us,Mix_us");
            var t=out("timing","key,method,detectors,edges,sample,corr_in_mix,mean_clicks,min_us,q1_us,median_us,q3_us,max_us,wall_median_us");
            var p=out("policy","key,d_bin,quota_pct,train_n,train_gain,probability,test_n,test_gain,series_gap_se_pp")){
            for(var c:data.values()){
                c.publish(q,t,p);groups.computeIfAbsent(c.group,k->new ArrayList<>()).add(c);
            }
        }
        require(groups.size()==4);scaling(groups);
    }
}
