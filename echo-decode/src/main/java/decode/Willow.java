package decode;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;
import static java.nio.charset.StandardCharsets.UTF_8;

/** Archived two-pass decoding. Neither model selection nor ordering uses test labels. */
public final class Willow {
    static final int HALF=100000;
    static final int[] BUDGET={0,10,25,50,75,100};
    static final String[] STRATA={"t2_XX","t2_ZZ","t3_XX","t3_ZZ"};
    static void check(boolean ok){if(!ok)throw new IllegalArgumentException("invalid Willow table or budget");}
    static List<String[]> rows(String table) throws IOException {
        return Files.readAllLines(Path.of("data/willow_"+table+".csv")).stream().skip(1).map(s->s.split(",")).toList();
    }
    static PrintWriter output(String table,String columns) throws IOException {
        var out=new PrintWriter("results/willow_"+table+".csv",UTF_8);
        out.println(columns);return out;
    }
    static final class Counts {
        int n,s,c,plus,minus;
        void add(Counts a){n+=a.n;s+=a.s;c+=a.c;plus+=a.plus;minus+=a.minus;}
        Counts(){}
        Counts(String[] v){
            n=Integer.parseInt(v[4]);s=Integer.parseInt(v[5]);c=Integer.parseInt(v[6]);
            plus=Integer.parseInt(v[7]);minus=Integer.parseInt(v[8]);
            check(n>0&&s+plus==c+minus&&s>=minus&&minus>=0&&plus>=0&&s+plus<=n);
        }
        int gain(){return c-s;}
    }
    static final class Bin { Counts fit=new Counts(),test=new Counts(); }
    // All cells have the same training denominator HALF before regularization.
    record Score(long a,long b) implements Comparable<Score>{
        public int compareTo(Score t){return Long.compare(a*t.b,b*t.a);}
        double value(){return (double)a/b;}
    }
    static final class Series {
        final String id,group;
        final int cycles;
        final Bin[] bins=new Bin[25];
        final Counts fit=new Counts(),test=new Counts();
        final int[] success={-1,-1};
        final boolean[][] present=new boolean[2][25];
        Series(String id,int cycles){
            this.id=id;this.cycles=cycles;group=id.substring(0,2)+id.substring(id.length()-3);
            Arrays.setAll(bins,j->new Bin());
        }
        void ingest(String[] v){
            int k=Integer.parseInt(v[2])*5+Integer.parseInt(v[3]);boolean train=v[1].equals("train");
            check(train||v[1].equals("test"));int z=train?0:1;
            check(!present[z][k]);present[z][k]=true;
            var cell=new Counts(v);
            (train?fit:test).add(cell);
            (train?bins[k].fit:bins[k].test).add(cell);
        }
        List<Result> allocate(boolean useH,PrintWriter weights) {
            check(fit.n==HALF&&test.n==HALF&&success[0]==fit.s+test.s&&success[1]==fit.c+test.c);
            String model=useH?"DH":"D";
            var ordered=new TreeMap<Score,List<Integer>>(Comparator.reverseOrder());
            for(int k=0;k<25;k++){
                var b=bins[k];var source=new Counts();
                if(useH)source.add(b.fit);
                else for(int j=0;j<5;j++)source.add(bins[(k/5)*5+j].fit);
                // Rational scores ensure that ties receive exactly the same allocation.
                Score score=new Score(200L*source.gain()+fit.gain(),200L*(source.n+500L));
                if(b.test.n>0)ordered.computeIfAbsent(score,z->new ArrayList<>()).add(k);
            }
            var list=new ArrayList<Result>();
            for(int quota:BUDGET){
                int left=quota*HALF/100;
                double fixed=0,broken=0;
                for(var item:ordered.entrySet()){
                    Counts sum=new Counts();
                    for(int k:item.getValue())sum.add(bins[k].test);
                    int take=min(left,sum.n);left-=take;
                    double p=(double)take/sum.n;
                    fixed+=p*sum.plus;broken+=p*sum.minus;
                    if(quota==25)for(int k:item.getValue())
                        weights.printf("%s,%s,%d,%d,%.12f,%.12f%n",id,model,k/5,k%5,item.getKey().value(),p);
                }
                check(left==0);
                list.add(new Result(this,model,quota,fixed,broken));
            }
            return list;
        }
    }
    record Result(Series s,String model,int quota,double fixed,double broken){
        double smart(){return s.test.s+fixed-broken;}
        double random(){return s.test.s+quota/100.0*s.test.gain();}
        double benefit(){return 100*(smart()-random())/HALF;}
        void write(PrintWriter out){
            out.printf("%s,%s,%d,%s,%d,%d,%d,%d,%d,%d,%.8f,%.8f,%.8f,%.8f,%.10f%n",
                s.id,s.group,s.cycles,model,quota,HALF,s.test.s,s.test.c,s.test.plus,s.test.minus,
                fixed,broken,smart(),random(),benefit());
        }
    }
    static void summary(List<Result> rows,String scope,PrintWriter out){
        int n=rows.size(),good=0,total=n*HALF;check(n>1);
        double std=0,corr=0,smart=0,random=0,rescue=0,spoil=0;
        for(Result r:rows){
            std+=r.s.test.s;corr+=r.s.test.c;smart+=r.smart();random+=r.random();
            rescue+=r.fixed;spoil+=r.broken;if(r.benefit()>1e-10)good++;
        }
        double delta=100*(smart-random)/total,dev=0;
        for(Result r:rows)dev+=pow(r.benefit()-delta,2);
        double se=sqrt(dev/(n*(n-1)));
        var r=rows.get(0);
        out.printf("%s,%s,%d,%d,%d,%.8f,%.8f,%.8f,%.8f,%.10f,%.10f,%d,%.10f,%.6f,%.6f,%.6f%n",
            scope,r.model,r.quota,n,total,100*std/total,100*corr/total,100*smart/total,100*random/total,
            delta,se,good,(smart-std)/(corr-std),rescue,spoil,smart-random);
    }
    public static void main(String[] args)throws IOException{
        Locale.setDefault(Locale.ROOT);Files.createDirectories(Path.of("results"));
        var series=new TreeMap<String,Series>();
        for(var v:rows("outcomes")){
            String id="t"+v[0]+"rv"+v[2]+"_ro"+v[3]+"_"+v[5];
            check(v[7].equals("200000"));
            var s=series.computeIfAbsent(id,k->new Series(k,Integer.parseInt(v[4])));
            int i=switch(v[6]){case "matching"->0;case "correlated_matching"->1;default->throw new IllegalArgumentException();};
            check(s.success[i]<0);s.success[i]=Integer.parseInt(v[8]);
        }
        check(series.size()==32);
        for(var v:rows("cells"))series.get(v[0]).ingest(v);
        try(var details=output("series","key,stratum,cycles,model,budget_pct,n,std_success,corr_success,all_rescued,all_spoiled,selected_rescued,selected_spoiled,smart_success,random_success,benefit_pp");
            var weights=output("policy","key,model,d_bin,h_bin,training_score,fraction_at_25");
            var agg=output("budget","scope,model,budget_pct,circuits,n,std_pct,corr_pct,smart_pct,random_pct,benefit_pp,se_circuit_pp,positive,share_of_gain,rescued,spoiled,extra_correct")){
            for(boolean useH:new boolean[]{true,false}){
                var all=new ArrayList<Result>();
                for(var s:series.values())all.addAll(s.allocate(useH,weights));
                for(var r:all)r.write(details);
                for(int q:BUDGET){
                    var part=all.stream().filter(r->r.quota==q).toList();
                    summary(part,"all",agg);
                    if(q==25)for(String g:STRATA){
                        summary(part.stream().filter(r->r.s.group.equals(g)).toList(),g,agg);
                        summary(part.stream().filter(r->!r.s.group.equals(g)).toList(),"omit_"+g,agg);
                    }
                }
            }
        }
    }
}
