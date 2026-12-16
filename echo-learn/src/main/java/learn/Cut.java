package learn;

import java.io.*;
import java.math.BigInteger;
import java.nio.file.*;
import java.util.*;

/** Fixed signed cuts and per-record bounds from integer prefix constraints. */
public final class Cut {
    static final int L=18,T=17,M=L*T, INF=1000000;
    static final Path DATA=Path.of("data"), OUT=Path.of("results");
    record Link(int other, int edge, boolean right) {}
    record PathInfo(int cost, int length, int[] signs) {}
    static final class Graph {
        final ArrayList<ArrayList<Link>> adj=new ArrayList<>();
        final int[] bits=new int[M], cost=new int[M];
        final int start=node(), end=node();
        final int[] val=new int[M];
        final int[] d=new int[M], prev=new int[M], edge=new int[M], queue=new int[M];
        final boolean[] queued=new boolean[M];
        int reads=0;
        final int[] left=new int[M], right=new int[M], init=new int[M];
        int node() {adj.add(new ArrayList<>());return adj.size()-1;}
        Graph(String mask) {
            if(mask.length()!=M)throw new IllegalArgumentException(mask);
            int[] h=new int[L+1];
            h[0]=start; h[L]=end;
            for(int t=0;t<T;t++){
                // Cumulative sums before and after a gate coincide at both its boundaries.
                for(int j=1;j<L;j++) if(t==0||(j+t)%2==1) h[j]=node();
                for(int j=0;j<L;j++) {
                    int e=t*L+j;
                    left[e]=h[j]; right[e]=h[j+1]; init[left[e]]=j; init[right[e]]=j+1;
                    bits[e]=mask.charAt(e)=='1'?reads++:-1;
                    cost[e]=bits[e]<0?1000:1;
                    adj.get(h[j]).add(new Link(h[j+1],e,true));
                    adj.get(h[j+1]).add(new Link(h[j],e,false));
                }
            }
        }
        // Lexicographic shortest path: fewest missing readings, then fewest known ones.
        PathInfo cut(boolean signed) {
            Arrays.fill(d,INF); Arrays.fill(queued,false); d[start]=0;
            for(;;) {
                int u=-1;
                for(int v=0;v<adj.size();v++)
                    if(!queued[v] && (u<0||d[v]<d[u])) u=v;
                if(u==end)break;
                queued[u]=true;
                for(Link e:adj.get(u)) if(signed || e.right){
                    int v=e.other,w=d[u]+cost[e.edge];
                    if(w<d[v]){
                        d[v]=w; prev[v]=u;
                        edge[v]=(e.edge+1)*(e.right?1:-1);
                    }
                }
            }
            int[] signs=new int[M]; int n=0;
            for(int u=end;u!=start;u=prev[u]) {
                if(++n>M)throw new IllegalStateException();
                signs[Math.abs(edge[u])-1]=Integer.signum(edge[u]);
            }
            Arrays.fill(queued,false);
            return new PathInfo(d[end],n,signs);
        }
        // Shortest path on the graph of difference constraints, with negative reverse arcs.
        // For holes replace each known bit y by (1-y).
        int relax(int holes,int first) {
            queue[0]=first;
            int head=0,tail=1;
            while(head!=tail) {
                int u=queue[head]; head=(head+1)%M; queued[u]=false;
                var links=adj.get(u);
                for(int j=0;j<links.size();j++) {
                    Link a=links.get(j);
                    int x=val[a.edge];
                    int cost=x<0?(a.right?1:0):((x^holes)*(a.right?1:-1));
                    int v=a.other,w=d[u]+cost;
                    if(w>=d[v])continue;
                    if(w<0)throw new IllegalArgumentException("Infeasible measurement record");
                    d[v]=w;
                    if(!queued[v]) {
                        queue[tail]=v; tail=(tail+1)%M; queued[v]=true;
                    }
                }
            }
            return d[end];
        }
        int onset;
        // Start with trivial prefix upper bounds. Insert one measurement at a time.
        // Only an endpoint violating the new equality needs to seed relaxation.
        int upper(int holes) {
            System.arraycopy(init,0,d,0,adj.size());
            Arrays.fill(val,-1);
            int threshold=holes==0?9:8;
            for(int e=0;e<M;e++) if(bits[e]>=0) {
                int x=observed[e]; val[e]=x;
                int u=left[e],v=right[e],y=x^holes;
                if(d[v]>d[u]+y) {
                    d[v]=d[u]+y;
                    relax(holes,v);
                } else if(d[u]>d[v]-y) {
                    d[u]=d[v]-y;
                    relax(holes,u);
                }
                if(d[end]<=threshold && onset<0) onset=e;
            }
            return d[end];
        }
        final int[] observed=new int[M];
        int interval(BigInteger record) {
            if(record.signum()<0||record.bitLength()>reads) throw new IllegalArgumentException("Record length");
            onset=-1;
            for(int e=0;e<M;e++) observed[e]=bits[e]<0?-1:record.testBit(bits[e])?1:0;
            return (L-upper(1))*100+upper(0);
        }
    }
    record Cell(int p,int sector,int lo,int hi) implements Comparable<Cell>{
        public int compareTo(Cell c){return Integer.compare(index(),c.index());}
        int index(){return ((p*100+sector)*100+lo)*100+hi;}
    }
    static TreeMap<Integer,Graph> masks() throws IOException {
        var all=new TreeMap<Integer,Graph>();
        try(var in=Files.newBufferedReader(DATA.resolve("cut_masks.csv"))){
            in.readLine();
            for(String row;(row=in.readLine())!=null;){
                String[] s=row.split(",");
                all.put(Integer.parseInt(s[0])*100+Integer.parseInt(s[1]),new Graph(s[2]));
            }
        }
        if(all.size()!=110)throw new IllegalStateException("Mask count");
        return all;
    }
    static Cell assess(int p, Graph g,int q,String rec,boolean otherPossible) {
        int r=g.interval(new BigInteger(rec)), lo=r/100, hi=r%100;
        if((g.onset<0)!=otherPossible)throw new IllegalStateException("Onset mismatch");
        if(q<lo||q>hi||otherPossible!=(lo<=19-q&&19-q<=hi))throw new IllegalStateException("Support mismatch "+p+" "+rec);
        return new Cell(p,q,lo,hi);
    }
    // This optional step consumes the much larger evaluation tables regenerated by the sampler.
    static void importIntervals(Path root) throws IOException {
        var all=masks(); var hist=new TreeMap<Cell,Integer>();
        int[][][] timing=new int[4][2][T+1];
        try(var sample=Files.newBufferedWriter(DATA.resolve("cut_examples.csv"))){
            sample.write("p_pct,sector,record,other_positive,lo,hi\n");
            for(int k=2;k<=5;k++){
                Graph g=all.get(k*1000+10);
                Path file=(k==2?root:root.resolve("p"+k)).resolve("eval.csv");
                int[] cnt=new int[2];
                try(var in=Files.newBufferedReader(file); var force=new BufferedOutputStream(Files.newOutputStream(Path.of("forced"+k+".bin")))) {
                    in.readLine();
                    for(String row;(row=in.readLine())!=null;){
                        String[] s=row.split(",");
                        int q=Integer.parseInt(s[0]);
                        boolean other=Double.parseDouble(s[q==9?3:2])>0;
                        Cell c=assess(k*10,g,q,s[1],other);
                        hist.merge(c,1,Integer::sum);
                        timing[k-2][q-9][g.onset<0?0:g.onset/L+1]++;
                        force.write(c.lo>9?10:c.hi<10?9:0);
                        if(cnt[q-9]++<128)sample.write(c.p+","+q+","+s[1]+","+(other?1:0)+","+c.lo+","+c.hi+"\n");
                    }
                }
                if(cnt[0]!=64000||cnt[1]!=64000)throw new IllegalStateException("Evaluation count");
                System.out.println("Completed "+file);
            }
        }
        try(var out=Files.newBufferedWriter(DATA.resolve("cut_onset.csv"))){
            out.write("p_pct,sector,layer_or_zero,n\n");
            for(int i=0;i<4;i++)for(int j=0;j<2;j++)for(int k=0;k<=T;k++)
                out.write((20+10*i)+","+(9+j)+","+k+","+timing[i][j][k]+"\n");
        }
        try(var out=Files.newBufferedWriter(DATA.resolve("cut_intervals.csv"))){
            out.write("p_pct,sector,lo,hi,n\n");
            for(var en:hist.entrySet()){
                var c=en.getKey();
                out.write(c.p+","+c.sector+","+c.lo+","+c.hi+","+en.getValue()+"\n");
            }
        }
    }
    public static void run() throws IOException {
        Files.createDirectories(OUT);
        var all=masks();
        try(var out=Files.newBufferedWriter(OUT.resolve("cut_fixed.csv"));
            var weights=Files.newBufferedWriter(OUT.resolve("cut_weights.csv"));
            var counts=Files.newBufferedWriter(OUT.resolve("cut_counts.csv"))){
            out.write("p_pct,seed,measured,full_layer,missing,known,positive,negative,missing_forward_only\n");
            weights.write("p_pct,seed,t,i,record_index,sign\n");
            counts.write("p_pct,masks,full_layer,exact_forward_only,exact_signed\n");
            int plain=0,fw=0,signed=0;
            for(var e:all.entrySet()){
                int p=e.getKey()/100,s=e.getKey()%100; Graph g=e.getValue();
                var c=g.cut(true); var f=g.cut(false);
                boolean full=false;
                for(int t=0;t<T;t++){
                    int n=0;
                    for(int i=0;i<L;i++)if(g.bits[t*L+i]>=0)n++;
                    if(n==L)full=true;
                }
                int pos=(L+c.length)/2,neg=c.length-pos;
                out.write(p+","+s+","+g.reads+","+(full?1:0)+","+c.cost/1000+","+c.cost%1000+","+pos+","+neg+","+f.cost/1000+"\n");
                if(c.cost<1000) {
                    signed++;
                    for(int j=0;j<M;j++) if(c.signs[j]!=0)
                        weights.write(p+","+s+","+j/L+","+j%L+","+g.bits[j]+","+c.signs[j]+"\n");
                }
                if(full)plain++;
                if(f.cost<1000)fw++;
                if(s==10){counts.write(p+",10,"+plain+","+fw+","+signed+"\n");plain=fw=signed=0;}
            }
        }
        try(var in=Files.newBufferedReader(DATA.resolve("cut_examples.csv"))){
            in.readLine(); int checked=0;
            for(String row;(row=in.readLine())!=null;){
                String[] a=row.split(",");
                int p=Integer.parseInt(a[0]);
                Cell c=assess(p,all.get(100*p+10),Integer.parseInt(a[1]),a[2],a[3].equals("1"));
                if(c.lo!=Integer.parseInt(a[4])||c.hi!=Integer.parseInt(a[5]))throw new IllegalStateException("Examples");
                checked++;
            }
            if(checked!=1024) throw new IllegalStateException("Example count");
        }
        long[][][] sums=new long[4][3][4];
        try(var in=Files.newBufferedReader(DATA.resolve("cut_intervals.csv"))){
            in.readLine();
            for(String row;(row=in.readLine())!=null;){
                int[] a=Arrays.stream(row.split(",")).mapToInt(Integer::parseInt).toArray();
                int p=a[0],q=a[1],lo=a[2],hi=a[3],n=a[4];
                if(q<lo||q>hi)throw new IllegalStateException();
                for(int k:new int[]{q-9,2}){
                    long[] z=sums[p/10-2][k];
                    z[0]+=n;
                    if(lo==hi)z[1]+=n;
                    if(19-q<lo||19-q>hi)z[2]+=n;
                    z[3]+=(long)n*(hi-lo);
                }
            }
        }
        int[][] byTime=new int[4][T+1];
        try(var in=Files.newBufferedReader(DATA.resolve("cut_onset.csv"))){
            in.readLine();
            for(String row;(row=in.readLine())!=null;) {
                int[] a=Arrays.stream(row.split(",")).mapToInt(Integer::parseInt).toArray();
                byTime[a[0]/10-2][a[2]]+=a[3];
            }
        }
        try(var out=Files.newBufferedWriter(OUT.resolve("cut_time.csv"))){
            out.write("p_pct,layer,certified,n,fraction\n");
            for(int i=0;i<4;i++){
                long total=sums[i][2][0];
                int cum=0;
                for(int k=1;k<=T;k++) {
                    cum+=byTime[i][k];
                    out.write((20+i*10)+","+k+","+cum+","+total+","+cum/(double)total+"\n");
                }
                if(cum!=sums[i][2][2]||cum+byTime[i][0]!=total)throw new IllegalStateException("Onset");
            }
        }
        try(var out=Files.newBufferedWriter(OUT.resolve("cut_adaptive.csv"))){
            out.write("p_pct,sector_or_both,n,unique_among_all,unique_among_9_10,certified_rate,mean_interval_width\n");
            for(int i=0;i<4;i++)for(int k=0;k<3;k++){
                long[] z=sums[i][k];
                if(z[0]!=(k==2?128000:64000))throw new IllegalStateException("Counts");
                out.write((20+i*10)+","+(k==2?"both":String.valueOf(k+9))+","+z[0]+","+z[1]+","+z[2]+","+(z[2]/(double)z[0])+","+(z[3]/(double)z[0])+"\n");
            }
        }
    }
    public static void main(String[] args) throws IOException {
        if(args.length==1)importIntervals(Path.of(args[0]));
        run();
    }
}
