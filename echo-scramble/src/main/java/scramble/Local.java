package scramble;
import java.util.*;
import java.io.*;
import static java.lang.Math.*;
import static scramble.Paths.*;
import static scramble.Tests.*;

/** Conditional on observed numbers of exact two-bit hits per mirror. */
public final class Local {
    static final int DRAWS=19999;
    static final long SEED=16122028;
    static class Cell {
        int n,events,active;
        double[] s,donor;
        int[] count,index;
        double obs,base,zz,one,meanDonor;
        Cell(Circuit c,List<Circuit> group){
            n=c.n/2;s=new double[n];count=new int[n];index=new int[n];donor=new double[N];
            double single=0,zzTotal=0;
            int t=0;
            for(int j=0;j<c.n;j++)if(j<c.edge[j]){
                double a=c.polar[j],b=c.polar[c.edge[j]],u=a*b,v=a+b-u;
                base+=u;single+=v;zzTotal+=u;zz+=u*u;one+=u*v;
                if(c.hit[j]>0){obs+=u*c.hit[j];events+=c.hit[j];count[active++]=c.hit[j];}
                index[t]=t;s[t++]=u;
            }
            check(n==t);base*=events/(double)n;zz*=events/zzTotal;one*=events/single;
            for(int i=0;i<N;i++){
                var a=group.get(i).polar;
                for(int j=0;j<c.n;j++)if(j<c.edge[j])
                    donor[i]+=(c.hit[j]-events/(double)n)*a[j]*a[c.edge[j]];
            }
            meanDonor=mean(donor);
        }
        double sample(SplittableRandom rng){
            double v=-base;
            for(int i=0;i<active;i++){
                int j=rng.nextInt(i,n),l=index[i];index[i]=index[j];index[j]=l;
                v+=count[i]*s[index[i]];
            }
            return v;
        }
    }
    static double report(PrintWriter out,String name,List<Cell> records){
        int hits=0,occupied=0;
        double obs=0,base=0,zz=0,one=0,off=0;
        for(var r:records){
            hits+=r.events;if(r.events>0)occupied++;
            obs+=r.obs;base+=r.base;zz+=r.zz;one+=r.one;off+=r.meanDonor;
        }
        double v=0,u=0,w=0;
        for(var r:records){
            v+=pow(r.obs-r.base-r.events*(obs-base)/hits,2);
            u+=pow(r.obs-r.zz-r.events*(obs-zz)/hits,2);
            w+=pow(r.obs-r.one-r.events*(obs-one)/hits,2);
        }
        double scale=sqrt(records.size()/(records.size()-1.0))/hits;
        out.printf("%s,%d,%d,%d,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g%n",
                name,records.size(),occupied,hits,obs/hits,base/hits,(obs-base)/hits,off/hits,
                zz/hits,one/hits,sqrt(v)*scale,sqrt(u)*scale,sqrt(w)*scale);
        return (obs-base)/hits;
    }
    public static void main(String[] args)throws Exception{
        Locale.setDefault(Locale.ROOT);
        var groups=new TreeMap<String,List<Circuit>>();
        for(var c:Paths.load())groups.computeIfAbsent(c.series+","+c.n+","+c.d,t->new ArrayList<>()).add(c);
        List<Cell> all=new ArrayList<>();
        double observed;
        try(var out=out("local_groups")){
            out.println("series,n,d,circuits,with_hits,hits,hit_mean,baseline,contrast,donor_null,ZZ,one_Pauli,se_flat,se_ZZ,se_one");
            for(var e:groups.entrySet()){
                var list=e.getValue();check(list.size()==N);
                List<Cell> details=new ArrayList<>();
                for(var c:list)details.add(new Cell(c,list));
                report(out,e.getKey(),details);all.addAll(details);
            }
            observed=report(out,"all,0,0",all);
        }
        int hits=all.stream().mapToInt(t->t.events).sum();check(hits==667);
        double[] center={0,all.stream().mapToDouble(t->t.meanDonor).sum()/hits};
        var rng=new SplittableRandom(SEED);
        int[] ix=new int[N];for(int j=0;j<N;j++)ix[j]=j;
        double[][] values=new double[2][DRAWS];
        for(int b=0;b<DRAWS;b++){
            double pairs=0,profiles=0;
            for(int g=0;g<all.size();g+=N){
                for(int j=N-1;j>0;j--){int i=rng.nextInt(j+1),v=ix[j];ix[j]=ix[i];ix[i]=v;}
                for(int j=0;j<N;j++){
                    var r=all.get(g+j);
                    pairs+=r.sample(rng);profiles+=r.donor[ix[j]];
                }
            }
            values[0][b]=pairs/hits;values[1][b]=profiles/hits;
        }
        try(var out=out("local")){
            out.println("shuffle,events,observed,center,mc_mean,mc_sd,q025,q975,extreme,draws,p,seed");
            for(int j=0;j<2;j++){
                double[] v=values[j];Arrays.sort(v);int count=0;
                for(double x:v)if(abs(x-center[j])>=abs(observed-center[j])-1e-12)count++;
                out.printf("%s,%d,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%d,%d,%.8f,%d%n",
                    j==0?"edges":"angles",hits,observed,center[j],mean(v),sd(v),v[499],v[19499],count,DRAWS,
                    (count+1.0)/(DRAWS+1),SEED);
            }
        }
    }
}
