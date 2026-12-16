package recheck;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import static java.lang.Math.*;

/** Fixed-grid tests using XEB output strings. No external dependencies. */
public class Grid {
    static final Path DATA = Path.of("data"), OUT = Path.of("results");
    static final int[] SIZES = {16,24,32,40};
    static final String[] RULES = {"balanced","nearest"};
    static final int FAMILY = 48, ALL = 3*FAMILY+16;
    static final Map<String,Circuit> circuits = new TreeMap<>();
    static final Map<String,Partition> exact = new TreeMap<>();

    static void require(boolean ok,String reason) {
        if (!ok) throw new IllegalArgumentException(reason);
    }
    static PrintWriter file(String name,String header) throws IOException {
        var out = new PrintWriter(Files.newBufferedWriter(OUT.resolve(name+".csv")));
        out.println(header); return out;
    }
    static double adjust(double p,int m) { return min(1,p*m); }
    static double step(int k) { return scalb(1.,-k); }
    static double first(double h,String rule) {
        return rule.equals("balanced") ? log(h/(-expm1(-h))) : h/2;
    }
    static String key(int n,int id,int k,String rule) { return n+"_"+id+"_"+k+"_"+rule; }
    static class Circuit {
        String group;
        int n,d,id,count;
        double[] x = new double[20];
        Circuit(String g,int n,int d,int id) { group=g; this.n=n;this.d=d;this.id=id; }
        Partition bins(int k,String rule,boolean usePT) {
            if (usePT || n>=32) return new Partition(step(k),rule);
            return Objects.requireNonNull(exact.get(key(n,id,k,rule)));
        }
        int below(double a) { int t=0;for(double v:x) if(v<a)t++;return t; }
        double fraction(double a) {
            if(n>=32)return -expm1(-a);
            // Thresholds 1/32 to 1/2 match the first cells of nearest rounding.
            return bins(-getExponent(a)-1,"nearest",false).cells.get(0).words/(double)(1<<n);
        }
    }
    record Cell(int words,int lower,double sum) {}
    static class Partition {
        double h,cut,m2,z,gamma,norm,err;
        Map<Integer,Cell> cells;
        Partition(double width,double threshold,double second,double rel,double norm) {
            h=width; cut=threshold; m2=second; err=rel; this.norm=norm; cells=new TreeMap<>();
        }
        Partition(double width,String rule) {
            h=width;cut=first(h,rule);m2=2;
            z=h*exp(-cut)/(-expm1(-h));
            gamma=cut+h/expm1(h); // E[X R] - 1, with R normalized
        }
        void finish(int n,String rule) {
            long count=0,units=0; double sum=0,xj=0;
            for(var entry:cells.entrySet()){
                int j=entry.getKey();Cell v=entry.getValue();
                double a=j==0?0:cut+(j-1)*h, b=cut+j*h;
                require(v.words>0&&v.lower>=0&&v.lower<=v.words&&v.sum>=v.words*a-1e-6&&
                        v.sum<=v.words*b+1e-6,"bad cell");
                count+=v.words;units+=(long)j*v.words;sum+=v.sum;xj+=j*v.sum;
            }
            z=h*units/count;gamma=(xj/units-1)/(m2-1);
            require(count==(1L<<n)&&abs(sum/count-1)<1e-10&&abs(norm-1)<1e-10&&err<1e-9&&m2>1&&
                    z>0&&cut>0&&cut<h,"state validation");
            if(rule.equals("balanced"))require(z==1,"nonconserving grid");
            else require(cut==h/2,"wrong threshold");
        }
        int level(double x) { return x<cut ? 0 : 1+(int)floor((x-cut)/h); }
        double left(int j) { return cut+(j-1)*h; }
        double ratio(int j) {
            if(cells==null) return 1/(1+exp(-h/2));
            Cell c=cells.get(j);return c.lower/(double)c.words;
        }
        double mean(int j) {
            if(cells==null) return left(j)+1-h/expm1(h);
            Cell c=cells.get(j);return c.sum/c.words;
        }
        // Orthogonal to 1 and x under uniform sampling. Its expectation under
        // a mixture with the rounded profile is f times the residual variance.
        double score(double x,int j) { return h*j/z-1-gamma*(x-1); }
    }
    static void load() throws IOException {
        Set<String> seen=new HashSet<>();
        for(var s:Files.readAllLines(DATA.resolve("observed.csv"))){
            if(s.startsWith("series,"))continue;
            var r=s.split(",");var code=String.join("_",Arrays.copyOf(r,4));
            var c=circuits.computeIfAbsent(code,t->new Circuit(r[0],Integer.parseInt(r[1]),
                                      Integer.parseInt(r[2]),Integer.parseInt(r[3])));
            double x=Double.parseDouble(r[9]),re=Double.parseDouble(r[6]),im=Double.parseDouble(r[7]);
            require(Integer.parseInt(r[5])==1&&seen.add(code+"_"+r[4])&&r[4].length()==c.n&&
                    x==scalb(re*re+im*im,c.n)&&x>0,"shot");
            c.x[c.count++]=x;
        }
        require(circuits.size()==550&&seen.size()==11000,"missing observations");
        for(var c:circuits.values())require(c.count==20,"incomplete circuit");
        try(var reader=new BufferedReader(new InputStreamReader(new GZIPInputStream(
                Files.newInputStream(DATA.resolve("cells.csv.gz"))),java.nio.charset.StandardCharsets.UTF_8))){
            reader.readLine();String line;
            while((line=reader.readLine())!=null){
                var r=line.split(",");int n=Integer.parseInt(r[0]),id=Integer.parseInt(r[1]),k=Integer.parseInt(r[2]);
                String rule=r[3];
                var p=exact.computeIfAbsent(key(n,id,k,rule),t->new Partition(step(k),Double.parseDouble(r[4]),
                      Double.parseDouble(r[9]),Double.parseDouble(r[10]),Double.parseDouble(r[11])));
                int j=Integer.parseInt(r[5]);
                require(p.cut==Double.parseDouble(r[4])&&p.cells.put(j,new Cell(Integer.parseInt(r[6]),
                           Integer.parseInt(r[7]),Double.parseDouble(r[8])))==null,"duplicate cell");
            }
        }
        require(exact.size()==1200,"missing exact partitions");
        for(Circuit c:circuits.values())if(c.n<=24)for(String rule:RULES)for(int k=-1;k<=4;k++)
            c.bins(k,rule,false).finish(c.n,rule);
    }
    // Cluster sums within each geometry. Depth-12 duplicates share a cluster.
    static class Scores {
        final TreeMap<Integer,TreeMap<Integer,Double>> groups=new TreeMap<>();
        void add(Circuit c,double v){
            groups.computeIfAbsent(c.d,d->new TreeMap<>()).merge(c.id,v,Double::sum);
        }
        int layouts(){return groups.values().stream().mapToInt(Map::size).sum();}
        double se(){
            double v=0;
            for(var g:groups.values()){
                double mean=g.values().stream().mapToDouble(x->x).average().orElseThrow();
                for(double x:g.values())v+=(x-mean)*(x-mean)*g.size()/(g.size()-1.);
            }
            return sqrt(v);
        }
    }
    // One-sided Gaussian survival, using a series near zero and the Mills
    // ratio continued fraction away from zero.
    static double upper(double x){
        if(x<0)return 1-upper(-x);
        double phi=exp(-x*x/2)/sqrt(2*PI);
        if(x>2){
            double t=0;for(int i=150;i>=1;i--)t=i/(x+t);return phi/(x+t);
        }
        double a=x,sum=x;
        for(int i=1;i<64;i++){a*=x*x/(2*i+1);sum+=a;}
        return .5-sum*phi;
    }
    static double invUpper(double p){
        double a=-10,b=10;
        for(int i=0;i<64;i++){double m=(a+b)/2;if(upper(m)>p)a=m;else b=m;}return (a+b)/2;
    }
    // Exact conditional lower tail with fixed trial probabilities.
    static double cdf(double[] p,int n,int k) {
        if(k<0)return 0;if(k>=n)return 1;
        double[] v=new double[k+1];v[0]=1;
        for(int i=0;i<n;i++){
            double r=p[i];
            for(int j=min(k,i+1);j>0;j--)v[j]=(1-r)*v[j]+r*v[j-1];
            v[0]*=1-r;
        }
        double result=0;for(double x:v)result+=x;return min(1,result);
    }
    static List<Circuit> select(int n,int minDepth,int omit){
        return circuits.values().stream().filter(c->c.n==n&&c.d>=minDepth&&c.d!=omit).toList();
    }
    static class Result {
        int n,shots,keep,low,layouts;
        double expected,prob,zHalf,zMean,sumMean,seMean,zDirect,sumDirect,seDirect,xeb;
    }
    static Result run(List<Circuit> cs,int k,String rule,boolean usePT,boolean computeCdf) {
        var half=new Scores();var mean=new Scores();var direct=new Scores();
        var s=new Result();s.n=cs.get(0).n;s.shots=cs.size()*20;
        double[] p=new double[s.shots];
        for(var c:cs) {
            var part=c.bins(k,rule,usePT);
            double a=0,b=0,w=0;
            for(double x:c.x){
                int j=part.level(x);s.xeb+=x-1;
                w+=part.score(x,j);
                if(j==0)continue; // never use the zero level for the within-step tests
                double fraction=part.ratio(j);p[s.keep++]=fraction;
                int low=x<part.left(j)+part.h/2 ? 1:0;
                a+=fraction-low;s.low+=low;s.expected+=fraction;
                b+=x-part.mean(j);
            }
            half.add(c,a);mean.add(c,b);direct.add(c,w);
            s.sumMean+=b;s.sumDirect+=w;
        }
        s.layouts=half.layouts();s.xeb/=s.shots;
        s.seMean=mean.se();s.seDirect=direct.se();
        s.zHalf=(s.expected-s.low)/half.se();s.zMean=s.sumMean/s.seMean;s.zDirect=s.sumDirect/s.seDirect;
        if(computeCdf)s.prob=cdf(p,s.keep,s.low);
        return s;
    }
    static void scans() throws IOException {
        try(var t=file("steps","n,k,b,h,delta,rule,reference,shots,layouts,retained,lower,expected_lower,observed_share,null_share,p_half,p_half_x48,p_half_x160,z_half_cluster,z_position_cluster,p_position,p_position_x48,p_position_x160");
            var a=file("smooth","n,k,b,h,rule,shots,layouts,score,cluster_se,z_grid,p_grid,p_grid_x48,p_grid_x160");
            var v=file("sensitivity","n,k,rule,variant,shots,retained,lower,expected_lower,z_half_cluster,z_position_cluster,z_grid");
            var u=file("calibration","n,k,rule,circuits,computed_probabilities,max_relative_error,max_norm_error,cut_avg,cut_PT,max_cut_deviation,mean_Z,Z_PT,max_deviation_Z");
            var f=file("power","n,k,b,h,rule,XEB,shots,expected_z,approximate_power,shots_for_80pct,alpha_per_test")){
            for(int n:SIZES)for(int k=-1;k<=4;k++)for(String rule:RULES) {
                double h=step(k);int b=n+k;
                var cs=select(n,10,-1);
                var r=run(cs,k,rule,false,true);
                t.printf("%d,%d,%d,%.6f,%.13g,%s,%s,%d,%d,%d,%d,%.8f,%.8f,%.8f,%.10g,%.10g,%.10g,%.8f,%.8f,%.10g,%.10g,%.10g%n",
                        n,k,b,h,scalb(1.,-b),rule,n<=24?"statevector":"PT",r.shots,r.layouts,r.keep,r.low,r.expected,
                        (double)r.low/r.keep,r.expected/r.keep,r.prob,adjust(r.prob,FAMILY),adjust(r.prob,ALL),
                        r.zHalf,r.zMean,upper(r.zMean),adjust(upper(r.zMean),FAMILY),adjust(upper(r.zMean),ALL));
                a.printf("%d,%d,%d,%.6f,%s,%d,%d,%.10g,%.10g,%.8f,%.10g,%.10g,%.10g%n",
                         n,k,b,h,rule,r.shots,r.layouts,r.sumDirect,r.seDirect,r.zDirect,upper(r.zDirect),
                         adjust(upper(r.zDirect),FAMILY),adjust(upper(r.zDirect),ALL));
                if(n<=24){
                    double err=0,norm=0,cut=0,z=0,diff=0,dz=0;
                    var pt=new Partition(h,rule);
                    for(var c:cs){
                        var w=c.bins(k,rule,false);
                        err=max(err,w.err);norm=max(norm,abs(w.norm-1));cut+=w.cut;
                        z+=w.z;diff=max(diff,abs(w.cut-pt.cut));dz=max(dz,abs(w.z-pt.z));
                    }
                    u.printf("%d,%d,%s,%d,%d,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g%n",
                        n,k,rule,cs.size(),(1L<<n)*cs.size(),err,norm,cut/cs.size(),pt.cut,diff,z/cs.size(),pt.z,dz);
                    variant(v,k,rule,"PT",run(cs,k,rule,true,false));
                }
                if(n==40){
                    variant(v,k,rule,"all_depths",run(select(n,8,-1),k,rule,false,false));
                    for(int d=10;d<=20;d+=2)
                        variant(v,k,rule,"omit_"+d,run(select(n,10,d),k,rule,false,false));
                    // Expected within-step position statistic under smooth sampling, PT approximation.
                    double variance=1-pow(h/(2*sinh(h/2)),2),d=first(h,rule),signal=r.xeb;
                    double rate=signal*sqrt(variance*exp(-d)/(1+signal*d));
                    double critical=invUpper(.05/ALL),z=rate*sqrt(r.shots);
                    f.printf("%d,%d,%d,%.6f,%s,%.8f,%d,%.7f,%.8f,%.0f,%.9f%n",n,k,b,h,rule,signal,r.shots,
                         z,upper(critical-z),ceil(pow((critical+invUpper(.2))/rate,2)),.05/ALL);
                }
            }
        }
    }
    static void variant(PrintWriter v,int k,String rule,String which,Result r){
        v.printf("%d,%d,%s,%s,%d,%d,%d,%.7f,%.8f,%.8f,%.8f%n",r.n,k,rule,which,r.shots,r.keep,
                     r.low,r.expected,r.zHalf,r.zMean,r.zDirect);
    }
    // Separate hypothesis: the FINAL distribution is fixed across shots, nondecreasing
    // in ideal p and integer-valued in units h/D. A witness below a forces the
    // probability of every string with X >= a to be at least h/D.
    static void finalGrid() throws IOException {
        try(var out=file("final_grid","n,k,b,h,shots,witness_circuits,remaining,observed_below_half,min_expected,support_conflicts,p_upper_bound,p_x16,p_x160,z_cluster");
            var detail=file("witnesses","series,n,depth,id,a,below_a,remaining,observed_in_band,word_fraction_above_a,word_fraction_in_band")){
            for(int n:SIZES)for(int k=-1;k<=2;k++) {
                var cs=select(n,10,-1);double h=step(k),minimum=0;int total=0,count=0,have=0,conflicts=0;
                double[] prob=new double[cs.size()*20];Scores sc=new Scores();
                for(var c:cs){
                    double a=.03125;while(a<=.25&&c.below(a)==0)a*=2;
                    if(a>.25){sc.add(c,0);continue;}
                    have++;
                    int below=c.below(a),r=c.count-below,obs=c.below(.5)-below;
                    double upper=1-c.fraction(a),band=c.fraction(.5)-c.fraction(a);
                    // The witness itself has positive mass in addition to the upper words.
                    if(h*(upper+scalb(1.,-n))>1)conflicts++;
                    double bound=min(1,h*band);
                    if(k==0)detail.printf("%s,%d,%d,%d,%.6f,%d,%d,%d,%.12g,%.12g%n",
                                      c.group,n,c.d,c.id,a,below,r,obs,upper,band);
                    Arrays.fill(prob,total,total+r,bound);total+=r;minimum+=r*bound;count+=obs;
                    sc.add(c,r*bound-obs);
                }
                // If the conditioning event itself is impossible, no conditional p is defined.
                String tail;
                if(conflicts>0)tail=",,,";
                else{
                    double p=cdf(prob,total,count);
                    tail=String.format("%.10g,%.10g,%.10g,%.8f",p,adjust(p,16),adjust(p,ALL),(minimum-count)/sc.se());
                }
                out.printf("%d,%d,%d,%.6f,%d,%d,%d,%d,%.8f,%d,%s%n",n,k,n+k,h,cs.size()*20,have,total,count,minimum,conflicts,tail);
            }
        }
    }
    // Sensitivity of the final distribution test to the band sizes and to depth.
    // Multipliers below one amount to an explicit lower envelope on every
    // circuit's fraction of words in [a,0.5), not an estimate of that fraction.
    static void stress() throws IOException {
        try(var out=file("final_sensitivity","n,variant,band_multiplier,shots,witness_circuits,remaining,observed,min_expected,p_bound,p_x160")){
            for(int n:SIZES)for(int omit : n==40 ? new int[]{-1,0,10,12,14,16,18,20} : new int[]{-1}){
                var cs=select(n,omit==0?8:10,omit);
                for(double factor : omit<0 ? new double[]{1,.95,.90,.85,.80} : new double[]{1}){
                    int have=0,obs=0,total=0;double minimum=0;
                    double[] prob=new double[20*cs.size()];
                    for(var c:cs){
                        double a=.03125;while(a<=.25&&c.below(a)==0)a*=2;
                        if(a>.25)continue;
                        int r=c.count-c.below(a);have++;obs+=c.below(.5)-c.below(a);
                        double chance=factor*(c.fraction(.5)-c.fraction(a));
                        Arrays.fill(prob,total,total+r,chance);total+=r;minimum+=chance*r;
                    }
                    double p=cdf(prob,total,obs);
                    out.printf("%d,%s,%.2f,%d,%d,%d,%d,%.8f,%.10g,%.10g%n",n,omit<0?"main":omit==0?"all_depths":"omit_"+omit,
                               factor,cs.size()*20,have,total,obs,minimum,p,adjust(p,ALL));
                }
            }
        }
    }
    // Constructive counterexample. Four output probabilities with denominator
    // 100 are realized exactly on average using a fresh random phase on a
    // lattice of FOUR equally spaced points. Use integers throughout.
    static void stochasticExample() throws IOException {
        int[] weights={3,12,26,59},sum=new int[4];
        try(var out=file("stochastic_example","offset,p1,p2,p3,p4")){
            for(int offset=0;offset<25;offset++){
                int[] hits=new int[4];
                for(int r=offset;r<100;r+=25){
                    int i=0,left=r;
                    while(left>=weights[i])left-=weights[i++];
                    hits[i]++;sum[i]++;
                }
                out.printf("%d,%.2f,%.2f,%.2f,%.2f%n",offset,hits[0]/4.,hits[1]/4.,hits[2]/4.,hits[3]/4.);
            }
            require(Arrays.equals(weights,sum),"expected probability preservation");
            out.printf("average,%.2f,%.2f,%.2f,%.2f%n",sum[0]/100.,sum[1]/100.,sum[2]/100.,sum[3]/100.);
        }
    }
    static void checks(){
        require(abs(upper(1.96)-.0249978951482204)<1e-12&&abs(upper(3.5)-.0002326290790355)<1e-12,"normal tail");
        require(abs(cdf(new double[]{.1,.6},2,0)-.36)<1e-12&&abs(cdf(new double[]{.25,.75,.5},3,1)-.5)<1e-12,"CDF");
        for(int k=-1;k<=4;k++)for(String rule:RULES) {
            double h=step(k);var q=new Partition(h,rule);double sr=0,sxr=0,mu=0;
            for(int j=1;j<2000;j++){
                double mass=exp(-q.left(j))*(-expm1(-h)),r=j*h/q.z;
                sr+=mass*r;sxr+=mass*q.mean(j)*r;mu+=mass*q.mean(j);
            }
            require(abs(sr-1)<1e-11&&abs(sxr-1-q.gamma)<1e-11&&
                    abs(mu-(1+q.cut)*exp(-q.cut))<1e-11,"PT normalization");
        }
    }
    public static void main(String[] args) throws IOException {
        Locale.setDefault(Locale.ROOT);checks();load();Files.createDirectories(OUT);scans();finalGrid();stress();stochasticExample();
        System.out.println("Checked 550 circuits, 100 exact statevectors, 48 grid models and 16 final-grid checks.");
    }
}
